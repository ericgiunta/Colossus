//  Copyright 2022 - 2026, Eric King-Giunta and the project collaborators, Please see main R package for license and usage details

#include <RcppEigen.h>

#include "Subterms_Risk.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#include <Eigen/Core>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <random>
#include <ctime>
#include <functional>
#include <algorithm>
#include <set>

#include "Colossus_types.h"


//  [[Rcpp::depends(RcppEigen)]]
//  [[Rcpp::plugins(openmp)]]

using std::string;
using std::vector;
using std::transform;
using std::plus;
using std::endl;
using std::invalid_argument;
using std::set;
using std::isinf;
using std::isnan;

using Eigen::Map;
using Eigen::Ref;
using Eigen::MatrixXd;
using Eigen::ArrayXd;
using Eigen::SparseMatrix;
using Eigen::VectorXd;

using Rcpp::as;
using Rcpp::IntegerVector;
using Rcpp::StringVector;
using Rcpp::Rcout;
using Rcpp::sum;
using Rcpp::head;

//' Utility function to calculate the term and subterm values
//'
//' \code{Make_subterms} Called to update term matrices, Uses lists of term numbers and types to apply formulas
//' @inheritParams CPP_template
//'
//' @return Updates matrices in place: subterm matrices, Term matrices
//' @noRd
//
void Make_subterms(const int& totalnum, const IntegerVector& term_n, const StringVector&  tform, const IntegerVector& dfc, const int& fir, MatrixXd& T0, MatrixXd& Td0, MatrixXd& Tdd0, MatrixXd& Dose, MatrixXd& nonDose, MatrixXd& TTerm, MatrixXd& nonDose_LIN, MatrixXd& nonDose_PLIN, MatrixXd& nonDose_LOGLIN, const  VectorXd& beta_0, const Ref<const MatrixXd>& df0, const double& dint, const double& dslp, const int& nthreads, const IntegerVector& KeepConstant, const IntegerVector& constant_descent) {
    //  Calculates the sub term values
    // Reset the derivative values
    Td0 = MatrixXd::Constant(Td0.rows(), Td0.cols(), 0.0);
    Tdd0 = MatrixXd::Constant(Tdd0.rows(), Tdd0.cols(), 0.0);
    //  reset the subterm counts
    Dose = MatrixXd::Constant(T0.rows(), Dose.cols(), 0.0);  //  matrix of the total dose term values
    nonDose_LIN = MatrixXd::Constant(T0.rows(), Dose.cols(), 0.0);  //  matrix of Linear subterm values
    nonDose_PLIN = MatrixXd::Constant(T0.rows(), Dose.cols(), 1.0);  //  matrix of Loglinear subterm values
    nonDose_LOGLIN = MatrixXd::Constant(T0.rows(), Dose.cols(), 1.0);  //  matrix of Product linear subterm values
    vector<int> lin_count(nonDose.cols(), 0);
    vector<int> dose_count(nonDose.cols(), 0);
    #ifdef _OPENMP
    #pragma omp declare reduction(eig_plus: MatrixXd: omp_out = omp_out.array() + omp_in.array()) initializer(omp_priv = MatrixXd::Constant(omp_orig.rows(), omp_orig.cols(), 0.0))
    #pragma omp declare reduction(eig_mult: MatrixXd: omp_out = omp_out.array() * omp_in.array()) initializer(omp_priv = MatrixXd::Constant(omp_orig.rows(), omp_orig.cols(), 1.0))
    #pragma omp declare reduction(vec_int_plus : vector<int> : \
            transform(omp_out.begin(), omp_out.end(), omp_in.begin(), omp_out.begin(), plus<int>())) \
            initializer(omp_priv = vector<int>(omp_orig.size(), 0))
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads) reduction(eig_plus:Dose, nonDose_LIN, nonDose_PLIN) reduction(eig_mult:nonDose_LOGLIN) reduction(vec_int_plus:lin_count, dose_count)
    #endif
    for (int ij = 0; ij < totalnum; ij++) {
        int df0_c = dfc[ij] - 1;
        int tn = term_n[ij];
        if (as<string>(tform[ij]) == "loglin") {
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]).matrix();
            T0.col(ij) = T0.col(ij).array().exp();
            nonDose_LOGLIN.col(tn) = nonDose_LOGLIN.col(tn).array() * T0.col(ij).array();

        } else if (as<string>(tform[ij]) == "lin") {
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]).matrix();
            nonDose_LIN.col(tn) = nonDose_LIN.col(tn).array() + T0.col(ij).array();
            lin_count[tn] = lin_count[tn] + 1;

        } else if (as<string>(tform[ij]) == "plin") {
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]).matrix();
            nonDose_PLIN.col(tn) = nonDose_PLIN.col(tn).array() + T0.col(ij).array();

        } else if (as<string>(tform[ij]) == "loglin_slope") {
            T0.col(ij) = beta_0[ij] * (beta_0[ij + 1] * df0.col(df0_c)).array().exp();
            T0.col(ij + 1) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "loglin_top") {
            if (ij == 0) {
                T0.col(ij) = (beta_0[ij] * df0.col(df0_c)).array().exp();
                Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
                dose_count[tn] = dose_count[tn] + 1;

            } else if (tform[ij - 1] != "loglin_slope") {
                T0.col(ij) = (beta_0[ij] * df0.col(df0_c)).array().exp();
                Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
                dose_count[tn] = dose_count[tn] + 1;
            }
        } else if (as<string>(tform[ij]) == "lin_slope") {
            int df0_int = dfc[ij+1] - 1;
            T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]);
            T0.col(ij) = (T0.col(ij).array() < 0).select(0, T0.col(ij));
            T0.col(ij) = beta_0[ij] * T0.col(ij);
            T0.col(ij + 1) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "lin_int") {
        } else if (as<string>(tform[ij]) == "quad_slope") {
            T0.col(ij) = beta_0[ij] * df0.col(df0_c).array().square();
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "step_slope") {
            int df0_int = dfc[ij+1] - 1;
            T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]);
            T0.col(ij) = (T0.col(ij).array() < 0).select(0.0, MatrixXd::Zero(T0.rows(), 1).array() + 1.0);
            T0.col(ij) = beta_0[ij] * T0.col(ij);
            T0.col(ij + 1) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "step_int") {
        } else if (as<string>(tform[ij]) == "lin_quad_slope") {
            int df0_int = dfc[ij+1] - 1;
            ArrayXd temp = (df0.col(df0_int).array() - beta_0[ij + 1]);
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]);
            T0.col(ij + 1) = (df0.col(df0_c).array().pow(2).array() * beta_0[ij] /2 / beta_0[ij + 1] + beta_0[ij] /2 * beta_0[ij + 1]);
            temp = (temp.array() < 0).select(T0.col(ij), T0.col(ij + 1));
            T0.col(ij) = temp.array();
            T0.col(ij + 1) = T0.col(ij).array();
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "lin_quad_int") {
        } else if (as<string>(tform[ij]) == "lin_exp_slope") {
            int df0_int = dfc[ij+1] - 1;
            T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]);  // difference between the value and threshold
            double c1 = 0.0;
            double a1 = 0.0;
            c1 = log(abs(beta_0[ij]/beta_0[ij+2])) - beta_0[ij + 1] * beta_0[ij+2];  // exponential intercept value
            if (beta_0[ij] * beta_0[ij+2] < 0) {  // for a negative linear slope
                a1 = beta_0[ij] * beta_0[ij + 1] + exp(c1 + beta_0[ij+2] * beta_0[ij + 1]);  // The piecewise intercept
                T0.col(ij+2) = (a1 - (c1 + (beta_0[ij+2]) * df0.col(df0_c).array()).array().exp().array()).array();  // value for above the threshold
            } else {  // for a positive linear slope
                a1 = beta_0[ij] * beta_0[ij + 1] - exp(c1 + beta_0[ij+2] * beta_0[ij + 1]);
                T0.col(ij+2) = (a1 + (c1 + (beta_0[ij+2]) * df0.col(df0_c).array()).array().exp().array()).array();
            }
            T0.col(ij + 1) = (df0.col(df0_c).array() * beta_0[ij]);
            T0.col(ij) = (T0.col(ij).array() < 0).select(T0.col(ij + 1), T0.col(ij+2));
            T0.col(ij + 1) = T0.col(ij);
            T0.col(ij+2) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "lin_exp_int") {
        } else if (as<string>(tform[ij]) == "lin_exp_exp_slope") {
        } else {
            throw invalid_argument("incorrect subterm type");
        }
    }
    //  Calculates the terms and derivatives
    for (int ijk = 0;  ijk < nonDose.cols(); ijk++) {  //  combines non-dose terms into a single term
        if (dose_count[ijk] == 0) {
            Dose.col(ijk) = Dose.col(ijk).array() * 0.0 + 1;
        }
        if (lin_count[ijk] == 0) {
            nonDose_LIN.col(ijk) = nonDose_LIN.col(ijk).array() * 0.0 + 1;  //  replaces missing data with 1
        }
        nonDose.col(ijk) = nonDose_LIN.col(ijk).array()  * nonDose_PLIN.col(ijk).array()  * nonDose_LOGLIN.col(ijk).array();
    }
    TTerm << Dose.array() * nonDose.array();
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (int ij = 0; ij < totalnum; ij++) {
        int df0_c = dfc[ij] - 1;
        int tn = term_n[ij];
        if (KeepConstant[ij] + constant_descent[ij] == 0) {
            int jk = ij - sum(head(KeepConstant, ij));
            if (as<string>(tform[ij]) == "loglin") {
                T0.col(ij) = nonDose_LOGLIN.col(tn);
                Td0.col(jk) = df0.col(df0_c).array() * T0.col(ij).array();
                Tdd0.col((jk)*(jk + 1)/2+jk) = df0.col(df0_c).array() * Td0.col(jk).array();
            } else if (as<string>(tform[ij]) == "plin") {
                T0.col(ij) = nonDose_PLIN.col(tn);
                Td0.col(jk) = df0.col(df0_c);
            } else if (as<string>(tform[ij]) == "loglin_slope") {
                T0.col(ij) = (beta_0[ij + 1] * df0.col(df0_c)).array().exp();
                Td0.col(jk) = T0.col(ij).array();
                Td0.col(jk + 1) = beta_0[ij] * T0.col(ij).array() * df0.col(df0_c).array();
                Tdd0.col((jk + 1)*(jk+2)/2+jk) = T0.col(ij).array() * df0.col(df0_c).array();
                Tdd0.col((jk + 1)*(jk+2)/2+jk + 1) = beta_0[ij] * T0.col(ij).array() * df0.col(df0_c).array().square().array();
                T0.col(ij)  = Dose.col(tn);
                T0.col(ij + 1) = Dose.col(tn);
            } else if (as<string>(tform[ij]) == "loglin_top") {
                if (ij == 0) {
                    T0.col(ij) = (beta_0[ij] * df0.col(df0_c)).array().exp();
                    Td0.col(jk) = T0.col(ij).array() * df0.col(df0_c).array();
                    Tdd0.col(jk * (jk + 1)/2 + jk) = T0.col(ij).array() * df0.col(df0_c).array().square().array();
                    T0.col(ij) = Dose.col(tn);
                } else if (tform[ij - 1] != "loglin_slope") {
                    T0.col(ij) = (beta_0[ij] * df0.col(df0_c)).array().exp();
                    Td0.col(jk) = T0.col(ij).array() * df0.col(df0_c).array();
                    Tdd0.col(jk * (jk + 1)/2 + jk) = T0.col(ij).array() * df0.col(df0_c).array().square().array();
                    T0.col(ij) = Dose.col(tn);
                } else if ((tform[ij - 1] == "loglin_slope") && (KeepConstant[ij - 1] +  + constant_descent[ij - 1] == 1)) {
                    T0.col(ij) = beta_0[ij - 1] * (beta_0[ij] * df0.col(df0_c)).array().exp();
                    Td0.col(jk) = T0.col(ij).array() * df0.col(df0_c).array();
                    Tdd0.col(jk * (jk + 1)/2 + jk) = T0.col(ij).array() * df0.col(df0_c).array().square().array();
                    T0.col(ij) = Dose.col(tn);
                    T0.col(ij - 1) = Dose.col(tn);
                }
            } else if (as<string>(tform[ij]) == "lin_slope") {
                int df0_int = dfc[ij+1] - 1;
                if (KeepConstant[ij + 1] +  + constant_descent[ij + 1] == 0) {
                    Td0.col(jk) = (df0.col(df0_int).array() - beta_0[ij + 1]);
                    T0.col(ij)  = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                    T0.col(ij + 1) = (df0.col(df0_int).array() - beta_0[ij + 1]-dint);
                    Td0.col(jk) = (Td0.col(jk).array()  < 0).select(0, Td0.col(jk));
                    T0.col(ij)  = (T0.col(ij).array()   < 0).select(0, T0.col(ij));
                    T0.col(ij + 1) = (T0.col(ij + 1).array() < 0).select(0, T0.col(ij + 1));
                    Td0.col(jk + 1) = beta_0[ij] * (T0.col(ij + 1).array() - T0.col(ij).array())/2.0/dint;
                    Tdd0.col((jk + 1)*(jk+2)/2+jk)  = (T0.col(ij + 1).array() - T0.col(ij).array())/2.0/dint;
                    Tdd0.col((jk + 1)*(jk+2)/2+jk + 1) = beta_0[ij] * (T0.col(ij + 1).array()-2.0*Td0.col(jk).array()+T0.col(ij).array()) / pow(dint, 2);
                    T0.col(ij)  = Dose.col(tn);
                    T0.col(ij + 1) = Dose.col(tn);
                } else {  //  Special case with a fixed intercept, but not a fixed slope
                    Td0.col(jk) = (df0.col(df0_int).array() - beta_0[ij + 1]);
                    Td0.col(jk) = (Td0.col(jk).array()  < 0).select(0, Td0.col(jk));
                    T0.col(ij)  = Dose.col(tn);
                    T0.col(ij + 1) = Dose.col(tn);
                }
            } else if (as<string>(tform[ij]) == "quad_slope") {
                Td0.col(jk) = df0.col(df0_c).array().square();
                T0.col(ij) = Dose.col(tn);
            } else if (as<string>(tform[ij]) == "step_slope") {
                int df0_int = dfc[ij+1] - 1;
                if (KeepConstant[ij + 1] +  + constant_descent[ij + 1] == 0) {
                    Td0.col(jk) = (df0.col(df0_int).array() - beta_0[ij + 1]);
                    T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                    T0.col(ij + 1) = (df0.col(df0_int).array() - beta_0[ij + 1]-dint);
                    Td0.col(jk) = (Td0.col(jk).array() < 0).select(0.0, MatrixXd::Zero(Td0.rows(), 1).array() + 1.0);
                    T0.col(ij)  = (T0.col(ij).array() < 0).select(0.0, MatrixXd::Zero(Td0.rows(), 1).array() + 1.0);
                    T0.col(ij + 1) = (T0.col(ij + 1).array() < 0).select(0.0, MatrixXd::Zero(Td0.rows(), 1).array() + 1.0);
                    Td0.col(jk + 1) = beta_0[ij] * (T0.col(ij + 1).array() - T0.col(ij).array()) / 2.0/dint;
                    Tdd0.col((jk + 1)*(jk+2)/2+jk) = (T0.col(ij + 1).array() - T0.col(ij).array()) / 2.0/dint;
                    Tdd0.col((jk + 1)*(jk+2)/2+jk + 1) = beta_0[ij] * (T0.col(ij + 1).array()-2.0*Td0.col(jk).array()+T0.col(ij).array()) / pow(dint, 2);
                    T0.col(ij) = Dose.col(tn);
                    T0.col(ij + 1) = Dose.col(tn);
                } else {  //  Special case with a fixed intercept, but not a fixed slope
                    Td0.col(jk) = (df0.col(df0_int).array() - beta_0[ij + 1]);
                    Td0.col(jk) = (Td0.col(jk).array() < 0).select(0.0, MatrixXd::Zero(Td0.rows(), 1).array() + 1.0);
                    T0.col(ij)  = Dose.col(tn);
                    T0.col(ij + 1) = Dose.col(tn);
                }

            } else if (as<string>(tform[ij]) == "lin_quad_slope") {
                int df0_int = dfc[ij+1] - 1;
                ArrayXd temp = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                ArrayXd temp0 = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                ArrayXd temp1 = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                double a1 = 0.0;
                double b1 = 0.0;
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                a1 = (beta_0[ij] - dslp) /2.0 / (beta_0[ij + 1]-dint);
                b1 = (beta_0[ij] - dslp) /2.0 * (beta_0[ij + 1]-dint);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij] - dslp));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij) = (temp.array() < 0).select(temp0, temp1);
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]-dint);
                a1 = (beta_0[ij] + dslp) /2.0 / (beta_0[ij + 1]+dint);
                b1 = (beta_0[ij] + dslp) /2.0 * (beta_0[ij + 1]+dint);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij] + dslp));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]);
                a1 = (beta_0[ij]) /2.0 / (beta_0[ij + 1]);
                b1 = (beta_0[ij]) /2.0 * (beta_0[ij + 1]);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij]));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                ArrayXd temp11 = (temp.array() < 0).select(temp0, temp1);
                Tdd0.col((jk + 1)*(jk+2)/2+jk+0) = (T0.col(ij + 1).array()-2.0*temp11.array()+T0.col(ij).array()) / (pow(dint, 2)+pow(dslp, 2));
                a1 = (beta_0[ij] + dslp) /2 / (beta_0[ij + 1]);
                b1 = (beta_0[ij] + dslp) /2 * (beta_0[ij + 1]);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij] + dslp));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]);
                a1 = (beta_0[ij] - dslp) /2 / (beta_0[ij + 1]);
                b1 = (beta_0[ij] - dslp) /2 * (beta_0[ij + 1]);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij] - dslp));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij) = (temp.array() < 0).select(temp0, temp1);
                Td0.col(jk)  = (T0.col(ij + 1).array() - T0.col(ij).array()) / 2/dslp;
                Tdd0.col((jk+0)*(jk + 1)/2+jk+0) = (T0.col(ij + 1).array()-2*temp11.array()+T0.col(ij).array()) / pow(dslp, 2);
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                a1 = beta_0[ij] /2 / (beta_0[ij + 1]-dint);
                b1 = beta_0[ij] /2 * (beta_0[ij + 1]-dint);
                temp0 = (df0.col(df0_c).array() * beta_0[ij]);
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij) = (temp.array() < 0).select(temp0, temp1);
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]-dint);
                a1 = (beta_0[ij]) /2 / (beta_0[ij + 1]+dint);
                b1 = (beta_0[ij]) /2 * (beta_0[ij + 1]+dint);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij]));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                Td0.col(jk + 1) = (T0.col(ij + 1).array() - T0.col(ij).array()) / 2/dint;
                Tdd0.col((jk + 1)*(jk+2)/2+jk + 1) = (T0.col(ij + 1).array()-2*temp11.array()+T0.col(ij).array()) / pow(dint, 2);
                T0.col(ij) = Dose.col(tn);
                T0.col(ij + 1) = Dose.col(tn);
            } else if (as<string>(tform[ij]) == "lin_exp_slope") {
                int df0_int = dfc[ij+1] - 1;
                //  the exp_exp_slope term must be greater than zero
                double eeslp = dslp;
                if (eeslp >= beta_0[ij+2]) {
                    eeslp = beta_0[ij+2]*0.9;
                }
                double c1 = 0.0;
                double a1 = 0.0;
                ArrayXd temp0 = (df0.col(df0_c).array() * (beta_0[ij]));
                ArrayXd temp1;
                double beta_00 = beta_0[ij];
                double beta_01 = beta_0[ij + 1];
                double beta_02 = beta_0[ij + 2];
                ArrayXd temp = (df0.col(df0_int).array() - beta_01);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                T0.col(ij) = (temp.array() < 0).select(temp0, temp1);
                beta_00 = beta_0[ij] + dslp;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_00 = beta_0[ij];
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                beta_00 = beta_0[ij] + dslp;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_00 = beta_0[ij];
                T0.col(ij+2) = (temp.array() < 0).select(temp0, temp1);
                Td0.col(jk)  = (T0.col(ij + 1).array() - T0.col(ij+2).array()) / 2/dslp;
                Tdd0.col((jk+0)*(jk + 1)/2+jk+0) = (T0.col(ij + 1).array() - 2*T0.col(ij).array() + T0.col(ij+2).array()) / pow(dslp, 2);
                beta_02 = beta_0[ij + 2] - eeslp;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_02 = beta_0[ij + 2];
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                beta_02 = beta_0[ij + 2] + eeslp;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_02 = beta_0[ij + 2];
                T0.col(ij+2) = (temp.array() < 0).select(temp0, temp1);
                Td0.col(jk+2) = (T0.col(ij+2).array() - T0.col(ij + 1).array()) / 2/eeslp;
                Tdd0.col((jk+2)*(jk+3)/2+jk+2) = (T0.col(ij+2).array()-2*T0.col(ij).array()+T0.col(ij + 1).array()) / pow(eeslp, 2);
                beta_01 = beta_0[ij + 1] + dint;
                temp = (df0.col(df0_int).array() - beta_01);
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_01 = beta_0[ij + 1];
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                beta_01 = beta_0[ij + 1] - dint;
                temp = (df0.col(df0_int).array() - beta_01);
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_01 = beta_0[ij + 1];
                T0.col(ij+2) = (temp.array() < 0).select(temp0, temp1);
                Td0.col(jk + 1) = (T0.col(ij+2).array() - T0.col(ij + 1).array()) / 2/dint;
                Tdd0.col((jk + 1)*(jk+2)/2+jk + 1) = (T0.col(ij+2).array()-2*T0.col(ij).array()+T0.col(ij + 1).array()) / pow(dint, 2);
                beta_00 = beta_0[ij] + dslp;
                beta_01 = beta_0[ij + 1] + dint;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_00 = beta_0[ij];
                beta_01 = beta_0[ij + 1];
                T0.col(ij+2) = (temp.array() < 0).select(temp0, temp1);
                beta_00 = beta_0[ij] - dslp;
                beta_01 = beta_0[ij + 1] - dint;
                temp = (df0.col(df0_int).array() - beta_01);
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_00 = beta_0[ij];
                beta_01 = beta_0[ij + 1];
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                Tdd0.col((jk + 1)*(jk+2)/2+jk+0) = (T0.col(ij+2).array()-2*T0.col(ij).array()+T0.col(ij + 1).array()) / (pow(dint, 2)+pow(dslp, 2));
                temp = (df0.col(df0_int).array() - beta_01);
                beta_00 = beta_0[ij] - dslp;
                beta_02 = beta_0[ij + 2] - eeslp;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_00 = beta_0[ij];
                beta_02 = beta_0[ij + 2];
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                beta_00 = beta_0[ij] + dslp;
                beta_02 = beta_0[ij + 2] + eeslp;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_00 = beta_0[ij];
                beta_02 = beta_0[ij + 2];
                T0.col(ij+2) = (temp.array() < 0).select(temp0, temp1);
                Tdd0.col((jk+2)*(jk+3)/2+jk+0) = (T0.col(ij+2).array()-2*T0.col(ij).array()+T0.col(ij + 1).array()) / (pow(dslp, 2)+pow(eeslp, 2));
                beta_01 = beta_0[ij + 1] - dint;
                beta_02 = beta_0[ij + 2] - eeslp;
                temp = (df0.col(df0_int).array() - beta_01);
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_01 = beta_0[ij + 1];
                beta_02 = beta_0[ij + 2];
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                beta_01 = beta_0[ij + 1] + dint;
                beta_02 = beta_0[ij + 2] + eeslp;
                temp = (df0.col(df0_int).array() - beta_01);
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_01 = beta_0[ij + 1];
                beta_02 = beta_0[ij + 2];
                T0.col(ij+2) = (temp.array() < 0).select(temp0, temp1);
                Tdd0.col((jk+2)*(jk+3)/2+jk + 1) = (T0.col(ij+2).array()-2*T0.col(ij).array()+T0.col(ij + 1).array()) / (pow(dint, 2)+pow(eeslp, 2));
                T0.col(ij)  = Dose.col(tn);
                T0.col(ij + 1) = Dose.col(tn);
                T0.col(ij+2) = Dose.col(tn);
            } else if (as<string>(tform[ij]) == "lin") {
                T0.col(ij) = nonDose_LIN.col(tn);
                Td0.col(jk) = df0.col(df0_c);
            }
        }
    }
    //  Adds in possible log-linear subterm second derivatives between DIFFERENT covariates
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (int ijk = 0; ijk < totalnum*(totalnum + 1)/2; ijk++) {
        int ij = 0;
        int jk = ijk;
        while (jk > ij) {
            ij++;
            jk -= ij;
        }
        int tij = term_n[ij];
        int tjk = term_n[jk];
        // int df0_ij = dfc[ij] - 1;
        int df0_jk = dfc[jk] - 1;
        if (KeepConstant[ij]+KeepConstant[jk] +  + constant_descent[ij] +  + constant_descent[jk] == 0) {
            int ij_ind = ij - sum(head(KeepConstant, ij));
            int jk_ind = jk - sum(head(KeepConstant, jk));
            if (tij == tjk) {
                if (as<string>(tform[ij]) == "loglin") {
                    if ((ij != jk) && (as<string>(tform[jk]) == "loglin")) {
                        Tdd0.col((ij_ind)*(ij_ind + 1)/2+jk_ind) = df0.col(df0_jk).array() * Td0.col(ij_ind).array();
                    }
                }
            }
        }
    }
    return;
}

//' Utility function to calculate the term and subterm values with gradient method
//'
//' \code{Make_subterms_Gradient} Called to update term matrices, Uses lists of term numbers and types to apply formulas, gradient method
//' @inheritParams CPP_template
//'
//' @return Updates matrices in place: subterm matrices, Term matrices
//' @noRd
//
void Make_subterms_Gradient(const int& totalnum, const IntegerVector& term_n, const StringVector&  tform, const IntegerVector& dfc, const int& fir, MatrixXd& T0, MatrixXd& Td0, MatrixXd& Dose, MatrixXd& nonDose, MatrixXd& TTerm, MatrixXd& nonDose_LIN, MatrixXd& nonDose_PLIN, MatrixXd& nonDose_LOGLIN, const  VectorXd& beta_0, const Ref<const MatrixXd>& df0, const double& dint, const double& dslp, const int& nthreads, const IntegerVector& KeepConstant, const IntegerVector& constant_descent) {
    //  Calculates the sub term values
    // Reset the derivative values
    Td0 = MatrixXd::Constant(Td0.rows(), Td0.cols(), 0.0);
    //  reset the subterm counts
    Dose = MatrixXd::Constant(T0.rows(), Dose.cols(), 0.0);  //  matrix of the total dose term values
    nonDose_LIN = MatrixXd::Constant(T0.rows(), Dose.cols(), 0.0);  //  matrix of Linear subterm values
    nonDose_PLIN = MatrixXd::Constant(T0.rows(), Dose.cols(), 1.0);  //  matrix of Loglinear subterm values
    nonDose_LOGLIN = MatrixXd::Constant(T0.rows(), Dose.cols(), 1.0);  //  matrix of Product linear subterm values
    vector<int> lin_count(nonDose.cols(), 0);
    vector<int> dose_count(nonDose.cols(), 0);
    #ifdef _OPENMP
    #pragma omp declare reduction(eig_plus: MatrixXd: omp_out = omp_out.array() + omp_in.array()) initializer(omp_priv = MatrixXd::Constant(omp_orig.rows(), omp_orig.cols(), 0.0))
    #pragma omp declare reduction(eig_mult: MatrixXd: omp_out = omp_out.array() * omp_in.array()) initializer(omp_priv = MatrixXd::Constant(omp_orig.rows(), omp_orig.cols(), 1.0))
    #pragma omp declare reduction(vec_int_plus : vector<int> : \
            transform(omp_out.begin(), omp_out.end(), omp_in.begin(), omp_out.begin(), plus<int>())) \
            initializer(omp_priv = vector<int>(omp_orig.size(), 0))
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads) reduction(eig_plus: nonDose_LIN, nonDose_PLIN) reduction(eig_mult:nonDose_LOGLIN) reduction(vec_int_plus:lin_count)
    #endif
    for (int ij = 0; ij < totalnum; ij++) {
        int df0_c = dfc[ij] - 1;
        int tn = term_n[ij];
        if (as<string>(tform[ij]) == "loglin") {
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]).matrix();
            T0.col(ij) = T0.col(ij).array().exp();
            nonDose_LOGLIN.col(tn) = nonDose_LOGLIN.col(tn).array() * T0.col(ij).array();
        } else if (as<string>(tform[ij]) == "lin") {
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]).matrix();
            nonDose_LIN.col(tn) = nonDose_LIN.col(tn).array() + T0.col(ij).array();
            lin_count[tn] = lin_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "plin") {
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]).matrix();
            nonDose_PLIN.col(tn) = nonDose_PLIN.col(tn).array() + T0.col(ij).array();
        } else if (as<string>(tform[ij]) == "loglin_slope") {
            T0.col(ij) = beta_0[ij] * (beta_0[ij + 1] * df0.col(df0_c)).array().exp();
            T0.col(ij + 1) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "loglin_top") {
            if (ij == 0) {
                T0.col(ij) = (beta_0[ij] * df0.col(df0_c)).array().exp();
                Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
                dose_count[tn] = dose_count[tn] + 1;
            } else if (tform[ij - 1] != "loglin_slope") {
                T0.col(ij) = (beta_0[ij] * df0.col(df0_c)).array().exp();
                Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
                dose_count[tn] = dose_count[tn] + 1;
            }
        } else if (as<string>(tform[ij]) == "lin_slope") {
            int df0_int = dfc[ij+1] - 1;
            T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]);
            T0.col(ij) = (T0.col(ij).array() < 0).select(0, T0.col(ij));
            T0.col(ij) = beta_0[ij] * T0.col(ij);
            T0.col(ij + 1) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "lin_int") {
        } else if (as<string>(tform[ij]) == "quad_slope") {
            T0.col(ij) = beta_0[ij] * df0.col(df0_c).array().square();
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "step_slope") {
            int df0_int = dfc[ij+1] - 1;
            T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]);
            T0.col(ij) = (T0.col(ij).array() < 0).select(0.0, MatrixXd::Zero(T0.rows(), 1).array() + 1.0);
            T0.col(ij) = beta_0[ij] * T0.col(ij);
            T0.col(ij + 1) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "step_int") {
        } else if (as<string>(tform[ij]) == "lin_quad_slope") {
            int df0_int = dfc[ij+1] - 1;
            ArrayXd temp = (df0.col(df0_int).array() - beta_0[ij + 1]);
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]);
            T0.col(ij + 1) = (df0.col(df0_c).array().pow(2).array() * beta_0[ij] /2 / beta_0[ij + 1] + beta_0[ij] /2 * beta_0[ij + 1]);
            temp = (temp.array() < 0).select(T0.col(ij), T0.col(ij + 1));
            T0.col(ij) = temp.array();
            T0.col(ij + 1) = T0.col(ij).array();
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "lin_quad_int") {
        } else if (as<string>(tform[ij]) == "lin_exp_slope") {
            int df0_int = dfc[ij+1] - 1;
            T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]);
            double c1 = 0.0;
            double a1 = 0.0;
            c1 = log(abs(beta_0[ij]/beta_0[ij+2])) - beta_0[ij + 1] * beta_0[ij+2];  // exponential intercept value
            if (beta_0[ij] * beta_0[ij+2] < 0) {  // for a negative linear slope
                a1 = beta_0[ij] * beta_0[ij + 1] + exp(c1 + beta_0[ij+2] * beta_0[ij + 1]);  // The piecewise intercept
                T0.col(ij+2) = (a1 - (c1 + (beta_0[ij+2]) * df0.col(df0_c).array()).array().exp().array()).array();  // value for above the threshold
            } else {  // for a positive linear slope
                a1 = beta_0[ij] * beta_0[ij + 1] - exp(c1 + beta_0[ij+2] * beta_0[ij + 1]);
                T0.col(ij+2) = (a1 + (c1 + (beta_0[ij+2]) * df0.col(df0_c).array()).array().exp().array()).array();
            }
            T0.col(ij + 1) = (df0.col(df0_c).array() * beta_0[ij]);
            T0.col(ij) = (T0.col(ij).array() < 0).select(T0.col(ij + 1), T0.col(ij+2));
            T0.col(ij + 1) = T0.col(ij);
            T0.col(ij+2) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "lin_exp_int") {
        } else if (as<string>(tform[ij]) == "lin_exp_exp_slope") {
        } else {
            throw invalid_argument("incorrect subterm type");
        }
    }
    //  Calculates the terms and derivatives
    for (int ijk = 0;  ijk < nonDose.cols(); ijk++) {  //  combines non-dose terms into a single term
        if (dose_count[ijk] == 0) {
            Dose.col(ijk) = Dose.col(ijk).array() * 0.0 + 1;
        }
        if (lin_count[ijk] == 0) {
            nonDose_LIN.col(ijk) = nonDose_LIN.col(ijk).array() * 0.0 + 1;  //  replaces missing data with 1
        }
        nonDose.col(ijk) = nonDose_LIN.col(ijk).array()  * nonDose_PLIN.col(ijk).array()  * nonDose_LOGLIN.col(ijk).array();
    }
    TTerm << Dose.array() * nonDose.array();
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (int ij = 0; ij < totalnum; ij++) {
        int df0_c = dfc[ij] - 1;
        int tn = term_n[ij];
        if (KeepConstant[ij]  + constant_descent[ij] == 0) {
            int jk = ij - sum(head(KeepConstant, ij));
            if (as<string>(tform[ij]) == "loglin") {
                T0.col(ij) = nonDose_LOGLIN.col(tn);
                Td0.col(jk) = df0.col(df0_c).array() * T0.col(ij).array();
                //  Tdd0.col((jk)*(jk + 1)/2+jk) = df0.col(df0_c).array() * Td0.col(jk).array();
            } else if (as<string>(tform[ij]) == "plin") {
                T0.col(ij) = nonDose_PLIN.col(tn);
                Td0.col(jk) = df0.col(df0_c);
            } else if (as<string>(tform[ij]) == "lin") {
                T0.col(ij) = nonDose_LIN.col(tn);
                Td0.col(jk) = df0.col(df0_c);
            } else if (as<string>(tform[ij]) == "loglin_slope") {
                T0.col(ij) = (beta_0[ij + 1] * df0.col(df0_c)).array().exp();
                Td0.col(jk) = T0.col(ij).array();
                Td0.col(jk + 1) = beta_0[ij] * T0.col(ij).array() * df0.col(df0_c).array();
                T0.col(ij)  = Dose.col(tn);
                T0.col(ij + 1) = Dose.col(tn);
            } else if (as<string>(tform[ij]) == "loglin_top") {
                if (ij == 0) {
                    T0.col(ij) = (beta_0[ij] * df0.col(df0_c)).array().exp();
                    Td0.col(jk) = T0.col(ij).array() * df0.col(df0_c).array();
                    T0.col(ij) = Dose.col(tn);
                } else if (tform[ij - 1] != "loglin_slope") {
                    T0.col(ij) = (beta_0[ij] * df0.col(df0_c)).array().exp();
                    Td0.col(jk) = T0.col(ij).array() * df0.col(df0_c).array();
                    T0.col(ij) = Dose.col(tn);
                } else if ((tform[ij - 1] == "loglin_slope") && (KeepConstant[ij - 1] + constant_descent[ij - 1] == 1)) {
                    T0.col(ij) = beta_0[ij - 1] * (beta_0[ij] * df0.col(df0_c)).array().exp();
                    Td0.col(jk) = T0.col(ij).array() * df0.col(df0_c).array();
                    T0.col(ij) = Dose.col(tn);
                    T0.col(ij - 1) = Dose.col(tn);
                }
            } else if (as<string>(tform[ij]) == "lin_slope") {
                int df0_int = dfc[ij+1] - 1;
                if (KeepConstant[ij + 1] + constant_descent[ij + 1] == 0) {
                    Td0.col(jk) = (df0.col(df0_int).array() - beta_0[ij + 1]);
                    T0.col(ij)  = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                    T0.col(ij + 1) = (df0.col(df0_int).array() - beta_0[ij + 1]-dint);
                    Td0.col(jk) = (Td0.col(jk).array()  < 0).select(0, Td0.col(jk));
                    T0.col(ij)  = (T0.col(ij).array()   < 0).select(0, T0.col(ij));
                    T0.col(ij + 1) = (T0.col(ij + 1).array() < 0).select(0, T0.col(ij + 1));
                    Td0.col(jk + 1) = beta_0[ij] * (T0.col(ij + 1).array() - T0.col(ij).array())/2.0/dint;
                    T0.col(ij)  = Dose.col(tn);
                    T0.col(ij + 1) = Dose.col(tn);
                } else {  //  Special case with a fixed intercept, but not a fixed slope
                    Td0.col(jk) = (df0.col(df0_int).array() - beta_0[ij + 1]);
                    Td0.col(jk) = (Td0.col(jk).array()  < 0).select(0, Td0.col(jk));
                    T0.col(ij)  = Dose.col(tn);
                    T0.col(ij + 1) = Dose.col(tn);
                }
            } else if (as<string>(tform[ij]) == "quad_slope") {
                Td0.col(jk) = df0.col(df0_c).array().square();
                T0.col(ij) = Dose.col(tn);
            } else if (as<string>(tform[ij]) == "step_slope") {
                int df0_int = dfc[ij+1] - 1;
                if (KeepConstant[ij + 1] + constant_descent[ij + 1] == 0) {
                    Td0.col(jk) = (df0.col(df0_int).array() - beta_0[ij + 1]);
                    T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                    T0.col(ij + 1) = (df0.col(df0_int).array() - beta_0[ij + 1]-dint);
                    Td0.col(jk) = (Td0.col(jk).array() < 0).select(0.0, MatrixXd::Zero(Td0.rows(), 1).array() + 1.0);
                    T0.col(ij)  = (T0.col(ij).array() < 0).select(0.0, MatrixXd::Zero(Td0.rows(), 1).array() + 1.0);
                    T0.col(ij + 1) = (T0.col(ij + 1).array() < 0).select(0.0, MatrixXd::Zero(Td0.rows(), 1).array() + 1.0);
                    Td0.col(jk + 1) = beta_0[ij] * (T0.col(ij + 1).array() - T0.col(ij).array()) / 2.0/dint;
                    T0.col(ij) = Dose.col(tn);
                    T0.col(ij + 1) = Dose.col(tn);
                } else {  //  Special case with a fixed intercept, but not a fixed slope
                    Td0.col(jk) = (df0.col(df0_int).array() - beta_0[ij + 1]);
                    Td0.col(jk) = (Td0.col(jk).array() < 0).select(0.0, MatrixXd::Zero(Td0.rows(), 1).array() + 1.0);
                    T0.col(ij)  = Dose.col(tn);
                    T0.col(ij + 1) = Dose.col(tn);
                }
            } else if (as<string>(tform[ij]) == "lin_quad_slope") {
                int df0_int = dfc[ij+1] - 1;
                ArrayXd temp = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                ArrayXd temp0 = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                ArrayXd temp1 = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                double a1 = 0.0;
                double b1 = 0.0;
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                a1 = (beta_0[ij] - dslp) /2.0 / (beta_0[ij + 1]-dint);
                b1 = (beta_0[ij] - dslp) /2.0 * (beta_0[ij + 1]-dint);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij] - dslp));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij) = (temp.array() < 0).select(temp0, temp1);
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]-dint);
                a1 = (beta_0[ij] + dslp) /2.0 / (beta_0[ij + 1]+dint);
                b1 = (beta_0[ij] + dslp) /2.0 * (beta_0[ij + 1]+dint);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij] + dslp));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                a1 = (beta_0[ij] + dslp) /2 / (beta_0[ij + 1]);
                b1 = (beta_0[ij] + dslp) /2 * (beta_0[ij + 1]);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij] + dslp));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]);
                a1 = (beta_0[ij] - dslp) /2 / (beta_0[ij + 1]);
                b1 = (beta_0[ij] - dslp) /2 * (beta_0[ij + 1]);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij] - dslp));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij) = (temp.array() < 0).select(temp0, temp1);
                Td0.col(jk)  = (T0.col(ij + 1).array() - T0.col(ij).array()) / 2/dslp;
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]+dint);
                a1 = beta_0[ij] /2 / (beta_0[ij + 1]-dint);
                b1 = beta_0[ij] /2 * (beta_0[ij + 1]-dint);
                temp0 = (df0.col(df0_c).array() * beta_0[ij]);
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij) = (temp.array() < 0).select(temp0, temp1);
                temp = (df0.col(df0_int).array() - beta_0[ij + 1]-dint);
                a1 = (beta_0[ij]) /2 / (beta_0[ij + 1]+dint);
                b1 = (beta_0[ij]) /2 * (beta_0[ij + 1]+dint);
                temp0 = (df0.col(df0_c).array() * (beta_0[ij]));
                temp1 = (df0.col(df0_c).array().pow(2).array() * a1 + b1);
                T0.col(ij + 1) = (temp.array() < 0).select(temp0, temp1);
                Td0.col(jk + 1) = (T0.col(ij + 1).array() - T0.col(ij).array()) / 2/dint;
                T0.col(ij) = Dose.col(tn);
                T0.col(ij + 1) = Dose.col(tn);
            } else if (as<string>(tform[ij]) == "lin_exp_slope") {
                int df0_int = dfc[ij+1] - 1;
                //  the exp_exp_slope term must be greater than zero
                double eeslp = dslp;
                if (eeslp >= beta_0[ij+2]) {
                    eeslp = beta_0[ij+2]*0.9;
                }
                double c1 = 0.0;
                double a1 = 0.0;
                double beta_00 = beta_0[ij];
                double beta_01 = beta_0[ij + 1];
                double beta_02 = beta_0[ij + 2];
                ArrayXd temp1;
                ArrayXd temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                ArrayXd temp = (df0.col(df0_int).array() - beta_01);
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_00 = beta_0[ij] + dslp;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_00 = beta_0[ij];
                T0.col(ij+1) = (temp.array() < 0).select(temp0, temp1);
                beta_00 = beta_0[ij] - dslp;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_00 = beta_0[ij];
                T0.col(ij+2) = (temp.array() < 0).select(temp0, temp1);
                Td0.col(jk)  = (T0.col(ij + 1).array() - T0.col(ij+2).array()) / 2/dslp;
                beta_02 = beta_0[ij + 2] + eeslp;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_02 = beta_0[ij + 2];
                T0.col(ij+2) = (temp.array() < 0).select(temp0, temp1);
                beta_02 = beta_0[ij + 2] - eeslp;
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_02 = beta_0[ij + 2];
                T0.col(ij+1) = (temp.array() < 0).select(temp0, temp1);
                Td0.col(jk+2) = (T0.col(ij+2).array() - T0.col(ij + 1).array()) / 2/eeslp;
                beta_01 = beta_0[ij + 1] - dint;
                temp = (df0.col(df0_int).array() - beta_01);
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_01 = beta_0[ij + 1];
                T0.col(ij+1) = (temp.array() < 0).select(temp0, temp1);
                beta_01 = beta_0[ij + 1] + dint;
                temp = (df0.col(df0_int).array() - beta_01);
                temp0 = (df0.col(df0_c).array() * beta_00);
                c1 = log(abs(beta_00/beta_02)) - beta_01 * beta_02;  // exponential intercept value
                if (beta_00 * beta_02 < 0) {
                    a1 = beta_00 * beta_01 + exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 - (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                } else {
                    a1 = beta_00 * beta_01 - exp(c1 + beta_02 * beta_01);
                    temp1 = (a1 + (c1 + (beta_02) * df0.col(df0_c).array()).array().exp().array()).array();
                }
                beta_01 = beta_0[ij + 1];
                T0.col(ij+2) = (temp.array() < 0).select(temp0, temp1);
                Td0.col(jk + 1) = (T0.col(ij+2).array() - T0.col(ij + 1).array()) / 2/dint;
                T0.col(ij)  = Dose.col(tn);
                T0.col(ij + 1) = Dose.col(tn);
                T0.col(ij+2) = Dose.col(tn);
            }
        }
    }
    return;
}

//' Utility function to calculate the term and subterm values, but not derivatives
//'
//' \code{Make_subterms_Single} Called to update term matrices, Uses lists of term numbers and types to apply formulas
//' @inheritParams CPP_template
//'
//' @return Updates matrices in place: subterm matrices, Term matrices
//' @noRd
//
void Make_subterms_Single(const int& totalnum, const IntegerVector& term_n, const StringVector&  tform, const IntegerVector& dfc, const int& fir, MatrixXd& T0, MatrixXd& Dose, MatrixXd& nonDose, MatrixXd& TTerm, MatrixXd& nonDose_LIN, MatrixXd& nonDose_PLIN, MatrixXd& nonDose_LOGLIN, const  VectorXd& beta_0, const Ref<const MatrixXd>& df0, const int& nthreads, const IntegerVector& KeepConstant) {
    //  Calculates the sub term values
    //  reset the subterm counts
    Dose = MatrixXd::Constant(T0.rows(), Dose.cols(), 0.0);  //  matrix of the total dose term values
    nonDose_LIN = MatrixXd::Constant(T0.rows(), Dose.cols(), 0.0);  //  matrix of Linear subterm values
    nonDose_PLIN = MatrixXd::Constant(T0.rows(), Dose.cols(), 1.0);  //  matrix of Loglinear subterm values
    nonDose_LOGLIN = MatrixXd::Constant(T0.rows(), Dose.cols(), 1.0);  //  matrix of Product linear subterm values
    vector<int> lin_count(nonDose.cols(), 0);
    vector<int> dose_count(nonDose.cols(), 0);
    #ifdef _OPENMP
    #pragma omp declare reduction(eig_plus: MatrixXd: omp_out = omp_out.array() + omp_in.array()) initializer(omp_priv = MatrixXd::Constant(omp_orig.rows(), omp_orig.cols(), 0.0))
    #pragma omp declare reduction(eig_mult: MatrixXd: omp_out = omp_out.array() * omp_in.array()) initializer(omp_priv = MatrixXd::Constant(omp_orig.rows(), omp_orig.cols(), 1.0))
    #pragma omp declare reduction(vec_int_plus : vector<int> : \
            transform(omp_out.begin(), omp_out.end(), omp_in.begin(), omp_out.begin(), plus<int>())) \
            initializer(omp_priv = vector<int>(omp_orig.size(), 0))
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads) reduction(eig_plus:Dose, nonDose_LIN, nonDose_PLIN) reduction(eig_mult:nonDose_LOGLIN) reduction(vec_int_plus:lin_count, dose_count)
    #endif
    for (int ij = 0; ij < totalnum; ij++) {
        int df0_c = dfc[ij] - 1;
        int tn = term_n[ij];
        if (as<string>(tform[ij]) == "loglin") {
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]).matrix();
            T0.col(ij) = T0.col(ij).array().exp();
            nonDose_LOGLIN.col(tn) = nonDose_LOGLIN.col(tn).array() * T0.col(ij).array();
        } else if (as<string>(tform[ij]) == "lin") {
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]).matrix();
            nonDose_LIN.col(tn) = nonDose_LIN.col(tn).array() + T0.col(ij).array();
            lin_count[tn] = lin_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "plin") {
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]).matrix();
            nonDose_PLIN.col(tn) = nonDose_PLIN.col(tn).array() + T0.col(ij).array();
        } else if (as<string>(tform[ij]) == "loglin_slope") {
            T0.col(ij) = beta_0[ij] * (beta_0[ij + 1] * df0.col(df0_c)).array().exp();
            T0.col(ij + 1) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "loglin_top") {
            if (ij == 0) {
                T0.col(ij) = (beta_0[ij] * df0.col(df0_c)).array().exp();
                Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
                dose_count[tn] = dose_count[tn] + 1;
            } else if (tform[ij - 1] != "loglin_slope") {
                T0.col(ij) = (beta_0[ij] * df0.col(df0_c)).array().exp();
                Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
                dose_count[tn] = dose_count[tn] + 1;
            }
        } else if (as<string>(tform[ij]) == "lin_slope") {
            int df0_int = dfc[ij+1] - 1;
            T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]);
            T0.col(ij) = (T0.col(ij).array() < 0).select(0, T0.col(ij));
            T0.col(ij) = beta_0[ij] *T0.col(ij);
            T0.col(ij + 1) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "lin_int") {
        } else if (as<string>(tform[ij]) == "quad_slope") {
            T0.col(ij) = beta_0[ij] * df0.col(df0_c).array().square();
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "step_slope") {
            int df0_int = dfc[ij+1] - 1;
            T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]);
            T0.col(ij) = (T0.col(ij).array() < 0).select(0.0, MatrixXd::Zero(T0.rows(), 1).array() + 1.0);
            T0.col(ij) = beta_0[ij] * T0.col(ij);
            T0.col(ij + 1) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "step_int") {
        } else if (as<string>(tform[ij]) == "lin_quad_slope") {
            int df0_int = dfc[ij+1] - 1;
            ArrayXd temp = (df0.col(df0_int).array() - beta_0[ij + 1]);
            T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]);
            T0.col(ij + 1) = (df0.col(df0_c).array().pow(2).array() * beta_0[ij] /2 / beta_0[ij + 1] + beta_0[ij] /2 * beta_0[ij + 1]);
            temp = (temp.array() < 0).select(T0.col(ij), T0.col(ij + 1));
            T0.col(ij) = temp.array();
            T0.col(ij + 1) = temp.array();
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "lin_quad_int") {
        } else if (as<string>(tform[ij]) == "lin_exp_slope") {
            int df0_int = dfc[ij+1] - 1;
            T0.col(ij) = (df0.col(df0_int).array() - beta_0[ij + 1]);
            double c1 = 0.0;
            double a1 = 0.0;
            if (beta_0[ij] < 0) {
                c1 = log(- 1*beta_0[ij]/beta_0[ij+2]) + beta_0[ij + 1] * beta_0[ij+2];
                a1 = - 1*beta_0[ij] * beta_0[ij + 1] + exp(c1 - beta_0[ij+2] * beta_0[ij + 1]);
                T0.col(ij + 1) = (df0.col(df0_c).array() * beta_0[ij]);
                T0.col(ij+2) = - 1*(a1 - (c1 - (beta_0[ij+2]) * df0.col(df0_c).array()).array().exp().array()).array();
            } else {
                c1 = log(beta_0[ij]/beta_0[ij+2]) + beta_0[ij + 1] * beta_0[ij+2];
                a1 = beta_0[ij] * beta_0[ij + 1] + exp(c1 - beta_0[ij+2] * beta_0[ij + 1]);
                T0.col(ij + 1) = (df0.col(df0_c).array() * beta_0[ij]);
                T0.col(ij+2) = (a1 - (c1 - (beta_0[ij+2]) * df0.col(df0_c).array()).array().exp().array()).array();
            }
            T0.col(ij) = (T0.col(ij).array() < 0).select(T0.col(ij + 1), T0.col(ij+2));
            T0.col(ij + 1) = T0.col(ij);
            T0.col(ij+2) = T0.col(ij);
            Dose.col(tn) = Dose.col(tn).array() + T0.col(ij).array();
            dose_count[tn] = dose_count[tn] + 1;
        } else if (as<string>(tform[ij]) == "lin_exp_int") {
        } else if (as<string>(tform[ij]) == "lin_exp_exp_slope") {
        } else {
            throw invalid_argument("incorrect subterm type");
        }
    }
    //  Calculates the terms and derivatives
    for (int ijk = 0;  ijk < nonDose.cols(); ijk++) {  //  combines non-dose terms into a single term
        if (dose_count[ijk] == 0) {
            Dose.col(ijk) = Dose.col(ijk).array() * 0.0 + 1;
        }
        if (lin_count[ijk] == 0) {
            nonDose_LIN.col(ijk) = nonDose_LIN.col(ijk).array() * 0.0 + 1;  //  replaces missing data with 1
        }
        nonDose.col(ijk) = nonDose_LIN.col(ijk).array()  * nonDose_PLIN.col(ijk).array()  * nonDose_LOGLIN.col(ijk).array();
    }
    TTerm << Dose.array() * nonDose.array();
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (int ij = 0; ij < totalnum; ij++) {
        int tn = term_n[ij];
        if (as<string>(tform[ij]) == "loglin") {
            T0.col(ij) = nonDose_LOGLIN.col(tn);
        } else if (as<string>(tform[ij]) == "lin") {
            T0.col(ij) = nonDose_LIN.col(tn);
        } else if (as<string>(tform[ij]) == "plin") {
            T0.col(ij) = nonDose_PLIN.col(tn);
        } else if (as<string>(tform[ij]) == "loglin_slope") {
            T0.col(ij) = Dose.col(tn);
            T0.col(ij + 1) = Dose.col(tn);
        } else if (as<string>(tform[ij]) == "loglin_top") {
            if (ij == 0) {
                T0.col(ij) = Dose.col(tn);
            } else if (tform[ij - 1] != "loglin_slope") {
                T0.col(ij) = Dose.col(tn);
            }
        } else if (as<string>(tform[ij]) == "lin_slope") {
            T0.col(ij) = Dose.col(tn);
            T0.col(ij + 1) = Dose.col(tn);
        } else if (as<string>(tform[ij]) == "quad_slope") {
            T0.col(ij) = Dose.col(tn);
        } else if (as<string>(tform[ij]) == "step_slope") {
            T0.col(ij) = Dose.col(tn);
            T0.col(ij + 1) = Dose.col(tn);
        } else if (as<string>(tform[ij]) == "lin_quad_slope") {
            T0.col(ij) = Dose.col(tn);
            T0.col(ij + 1) = Dose.col(tn);
        } else if (as<string>(tform[ij]) == "lin_exp_slope") {
            T0.col(ij) = Dose.col(tn);
            T0.col(ij + 1) = Dose.col(tn);
            T0.col(ij+2) = Dose.col(tn);
        }
    }
    return;
}

//' Utility function to calculate the term and subterm values with the basic model
//'
//' \code{Make_subterms_Basic} Called to update term matrices, Uses lists of term numbers and types to apply formulas
//' @inheritParams CPP_template
//'
//' @return Updates matrices in place: subterm matrices, Term matrices
//' @noRd
//
void Make_subterms_Basic(const int& totalnum, const IntegerVector& dfc, MatrixXd& T0, const VectorXd& beta_0, const Ref<const MatrixXd>& df0, const int& nthreads) {
    //  Calculates the sub term values
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (int ij = 0; ij < totalnum; ij++) {
        int df0_c = dfc[ij] - 1;
        T0.col(ij) = (df0.col(df0_c).array() * beta_0[ij]).matrix();
        T0.col(ij) = T0.col(ij).array().exp();
    }
    return;
}

//' Utility function to calculate the term and subterm values
//'
//' \code{Make_subterms_Linear_ERR} Called to update subterms for Linear ERR simplification
//' @inheritParams CPP_template
//'
//' @return Updates matrices in place: subterm matrices, Term matrices
//' @noRd
//
void Make_subterms_Linear_ERR(const int& totalnum, const StringVector&  tform, const IntegerVector& dfc, MatrixXd& nonDose_PLIN, MatrixXd& nonDose_LOGLIN, const  VectorXd& beta_0, const Ref<const MatrixXd>& df0, const int& nthreads, const IntegerVector& KeepConstant, const IntegerVector& constant_descent) {
    //  Calculates the sub term values
    //  reset the subterm counts
    const int mat_row = df0.rows();
    nonDose_PLIN = MatrixXd::Constant(mat_row, 1, 1.0);  //  matrix of Loglinear subterm values
    nonDose_LOGLIN = MatrixXd::Constant(mat_row, 1, 1.0);  //  matrix of Product linear subterm values
    #ifdef _OPENMP
    #pragma omp declare reduction(eig_plus: MatrixXd: omp_out = omp_out.array() + omp_in.array()) initializer(omp_priv = MatrixXd::Constant(omp_orig.rows(), omp_orig.cols(), 0.0))
    #pragma omp declare reduction(eig_mult: MatrixXd: omp_out = omp_out.array() * omp_in.array()) initializer(omp_priv = MatrixXd::Constant(omp_orig.rows(), omp_orig.cols(), 1.0))
    #pragma omp declare reduction(vec_int_plus : vector<int> : \
            transform(omp_out.begin(), omp_out.end(), omp_in.begin(), omp_out.begin(), plus<int>())) \
            initializer(omp_priv = vector<int>(omp_orig.size(), 0))
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads) reduction(eig_plus:nonDose_PLIN) reduction(eig_mult:nonDose_LOGLIN)
    #endif
    for (int ij = 0; ij < totalnum; ij++) {
        int df0_c = dfc[ij] - 1;
        if (as<string>(tform[ij]) == "loglin") {
            nonDose_LOGLIN.col(0) = nonDose_LOGLIN.col(0).array() * (df0.col(df0_c).array() * beta_0[ij]).array().exp();
        } else if (as<string>(tform[ij]) == "plin") {
            nonDose_PLIN.col(0) = nonDose_PLIN.col(0).array() + (df0.col(df0_c).array() * beta_0[ij]).array();
        } else {
            throw invalid_argument("incorrect subterm type");
        }
    }
    return;
}

//' Utility function to calculate the risk and risk ratios
//'
//' \code{Make_Risks} Called to update risk matrices, Splits into cases based on model form, Uses lists of term numbers and types to apply different derivative formulas
//' @inheritParams CPP_template
//'
//' @return Updates matrices in place: Risk, Risk ratios
//' @noRd
//
void Make_Risks(const string& modelform, const StringVector& tform, const IntegerVector& term_n, const int& totalnum, const int& fir, const MatrixXd& T0, const MatrixXd& Td0, const MatrixXd& Tdd0, MatrixXd& Te, MatrixXd& R, MatrixXd& Rd, MatrixXd& Rdd, MatrixXd& Dose, MatrixXd& nonDose, MatrixXd& TTerm, MatrixXd& nonDose_LIN, MatrixXd& nonDose_PLIN, MatrixXd& nonDose_LOGLIN, MatrixXd& RdR, MatrixXd& RddR, const int& nthreads, const IntegerVector& KeepConstant, const IntegerVector& constant_descent, const double gmix_theta, const IntegerVector& gmix_term) {
    set<string> Dose_Iden;  //  list of dose subterms
    Dose_Iden.insert("loglin_top");
    Dose_Iden.insert("loglin_slope");
    Dose_Iden.insert("lin_slope");
    Dose_Iden.insert("lin_int");
    Dose_Iden.insert("quad_slope");
    Dose_Iden.insert("step_slope");
    Dose_Iden.insert("step_int");
    Dose_Iden.insert("lin_quad_slope");
    Dose_Iden.insert("lin_quad_int");
    Dose_Iden.insert("lin_exp_slope");
    Dose_Iden.insert("lin_exp_int");
    Dose_Iden.insert("lin_exp_exp_slope");
    MatrixXd Tterm_ratio = MatrixXd::Constant(Td0.rows(), Td0.cols(), 1.0);
    int reqrdnum = totalnum - sum(KeepConstant);
    // Reset the derivative values
    Rd = MatrixXd::Constant(Rd.rows(), Rd.cols(), 0.0);
    Rdd = MatrixXd::Constant(Rdd.rows(), Rdd.cols(), 0.0);
    RdR = MatrixXd::Zero(RdR.rows(), reqrdnum);  //  preallocates matrix for Risk to derivative ratios
    RddR = MatrixXd::Zero(RddR.rows(), reqrdnum*(reqrdnum + 1)/2);  //  preallocates matrix for Risk to second derivative ratios
    if (((modelform == "A") || (modelform == "PA") || (modelform == "PAE")) && (TTerm.cols() > 1)) {  //  same process used for all of the additive type models
        Te = TTerm.array().rowwise().sum().array();
        //  computes initial risk and derivatives
        if (modelform == "A") {
            R << Te.array();
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
            #endif
            for (int ijk = 0; ijk < totalnum*(totalnum + 1)/2; ijk++) {
                int ij = 0;
                int jk = ijk;
                while (jk > ij) {
                    ij++;
                    jk -= ij;
                }
                int tij = term_n[ij];
                int tjk = term_n[jk];
                if (KeepConstant[ij]+KeepConstant[jk] + constant_descent[ij] + constant_descent[jk] == 0) {
                    int ij_ind = ij - sum(head(KeepConstant, ij));
                    int jk_ind = jk - sum(head(KeepConstant, jk));
                    int p_ijk = ij_ind*(ij_ind + 1)/2 + jk_ind;
                    if (ij == jk) {
                        if (tform[ij] == "loglin") {
                            Rd.col(ij_ind) =  TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                            Rdd.col(p_ijk) = TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                        } else if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                            Rd.col(ij_ind) =  nonDose.col(tij).array() *   Td0.col(ij_ind).array();
                            Rdd.col(p_ijk) = nonDose.col(tij).array() *   Tdd0.col(p_ijk).array();
                        } else if (tform[ij] == "lin") {
                            Rd.col(ij_ind) =  nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() *   Td0.col(ij_ind).array();
                        } else if (tform[ij] == "plin") {
                            Rd.col(ij_ind) =  nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() *   Td0.col(ij_ind).array();
                        }
                        RdR.col(ij_ind) = R.col(0).array().pow(- 1).array() * Rd.col(ij_ind).array();
                    } else if (tij == tjk) {
                        if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                            if (tform[jk] == "loglin") {
                                Rdd.col(p_ijk) = nonDose.col(tij).array() * Td0.col(ij_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                            } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                                Rdd.col(p_ijk) = nonDose.col(tij).array() * Tdd0.col(p_ijk).array();
                            } else if (tform[jk] == "lin") {
                                Rdd.col(p_ijk) = nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                            } else if (tform[jk] == "plin") {
                                Rdd.col(p_ijk) = nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                            }
                        } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                            if (tform[ij] == "loglin") {
                                Rdd.col(p_ijk) = nonDose.col(tij).array() * Td0.col(jk_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                            } else if (tform[ij] == "lin") {
                                Rdd.col(p_ijk) = nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                            } else if (tform[ij] == "plin") {
                                Rdd.col(p_ijk) = nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                            }
                        } else if (tform[ij] == "loglin") {
                            if (tform[jk] == "loglin") {
                                Rdd.col(p_ijk) = TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                            } else if (tform[jk] == "lin") {
                                Rdd.col(p_ijk) = nonDose_PLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                            } else if (tform[jk] == "plin") {
                                Rdd.col(p_ijk) = nonDose_LIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                            }
                        } else if (tform[jk] == "loglin") {
                            if (tform[ij] == "lin") {
                                Rdd.col(p_ijk) = nonDose_PLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                            } else if (tform[ij] == "plin") {
                                Rdd.col(p_ijk) = nonDose_LIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                            }
                        } else if (tform[ij] == "lin") {
                            if (tform[jk] == "lin") {
                            } else if (tform[jk] == "plin") {
                                Rdd.col(p_ijk) = nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                            }
                        } else if (tform[jk] == "lin") {
                            if (tform[ij] == "plin") {
                                Rdd.col(p_ijk) = nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() *  Td0.col(ij_ind).array();
                            }
                        }
                    }
                    RddR.col(p_ijk) = R.col(0).array().pow(- 1).array() * Rdd.col(p_ijk).array();
                }
            }
        } else if ((modelform == "PAE") || (modelform == "PA")) {
            Te = Te.array() - TTerm.col(fir).array();
            if (modelform == "PAE") {
                Te = Te.array() + 1;
            }
            R << TTerm.col(fir).array() * Te.array();
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
            #endif
            for (int ijk = 0; ijk < totalnum*(totalnum + 1)/2; ijk++) {
                int ij = 0;
                int jk = ijk;
                while (jk > ij) {
                    ij++;
                    jk -= ij;
                }
                int tij = term_n[ij];
                int tjk = term_n[jk];
                if (KeepConstant[ij]+KeepConstant[jk] + constant_descent[ij] + constant_descent[jk] == 0) {
                    int ij_ind = ij - sum(head(KeepConstant, ij));
                    int jk_ind = jk - sum(head(KeepConstant, jk));
                    int p_ijk = ij_ind*(ij_ind + 1)/2 + jk_ind;
                    if (ij == jk) {
                        if (tij == fir) {
                            if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                                Rd.col(ij_ind) =  R.col(0).array() * Dose.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                RdR.col(ij_ind) = Dose.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                Rdd.col(p_ijk) = R.col(0).array() * Dose.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                RddR.col(p_ijk) = Dose.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                            } else if (tform[ij] == "lin") {
                                Rd.col(ij_ind) =  R.col(0).array() * nonDose_LIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                RdR.col(ij_ind) = nonDose_LIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                Rdd.col(p_ijk) = R.col(0).array() * nonDose_LIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                RddR.col(p_ijk) = nonDose_LIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                            } else if (tform[ij] == "plin") {
                                Rd.col(ij_ind) =  R.col(0).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                RdR.col(ij_ind) = nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                Rdd.col(p_ijk) = R.col(0).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                RddR.col(p_ijk) = nonDose_PLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                            } else if (tform[ij] == "loglin") {
                                Rd.col(ij_ind) =  R.col(0).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                RdR.col(ij_ind) = nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                Rdd.col(p_ijk) = R.col(0).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                RddR.col(p_ijk) = nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                            }
                        } else {
                            if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                                Rd.col(ij_ind) =  TTerm.col(fir).array() * nonDose.col(tij).array() * Td0.col(ij_ind).array();
                                RdR.col(ij_ind) = Te.array().pow(- 1).array() * nonDose.col(tij).array() * Td0.col(ij_ind).array();
                                Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose.col(tij).array() * Tdd0.col(p_ijk).array();
                                RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose.col(tij).array() * Tdd0.col(p_ijk).array();
                            } else if (tform[ij] == "lin") {
                                Rd.col(ij_ind) =  TTerm.col(fir).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array();
                                RdR.col(ij_ind) = Te.array().pow(- 1).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array();
                                Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Tdd0.col(p_ijk).array();
                                RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Tdd0.col(p_ijk).array();
                            } else if (tform[ij] == "plin") {
                                Rd.col(ij_ind) =  TTerm.col(fir).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array();
                                RdR.col(ij_ind) = Te.array().pow(- 1).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array();
                                Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Tdd0.col(p_ijk).array();
                                RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Tdd0.col(p_ijk).array();
                            } else if (tform[ij] == "loglin") {
                                Rd.col(ij_ind) =  TTerm.col(fir).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                RdR.col(ij_ind) = Te.array().pow(- 1).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                Rdd.col(p_ijk) = TTerm.col(fir).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                RddR.col(p_ijk) = Te.array().pow(- 1).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                            }
                        }
                    } else {
                        if (tij == tjk) {
                            if (tij == fir) {
                                if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                                    if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                                        Rdd.col(p_ijk) = R.col(0).array() * Dose.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                        RddR.col(p_ijk) = Dose.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                    } else if (tform[jk] == "lin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * Dose.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_LIN.col(tij).array().pow(- 1).array()    * Td0.col(jk_ind).array();
                                        RddR.col(p_ijk) = Dose.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_LIN.col(tij).array().pow(- 1).array()    * Td0.col(jk_ind).array();
                                    } else if (tform[jk] == "plin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * Dose.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array()   * Td0.col(jk_ind).array();
                                        RddR.col(p_ijk) = Dose.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array()   * Td0.col(jk_ind).array();
                                    } else if (tform[jk] == "loglin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * Dose.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                        RddR.col(p_ijk) = Dose.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                    }
                                } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                                    if (tform[ij] == "lin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * Dose.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_LIN.col(tij).array().pow(- 1).array()    * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Dose.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_LIN.col(tij).array().pow(- 1).array()    * Td0.col(ij_ind).array();
                                    } else if (tform[ij] == "plin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * Dose.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array()   * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Dose.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array()   * Td0.col(ij_ind).array();
                                    } else if (tform[ij] == "loglin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * Dose.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Dose.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                    }
                                } else if (tform[ij] == "loglin") {
                                    if (tform[jk] == "lin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_LIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                        RddR.col(p_ijk) = nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_LIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                    } else if (tform[jk] == "plin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                        RddR.col(p_ijk) = nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                    } else if (tform[jk] == "loglin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                        RddR.col(p_ijk) = nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                    }
                                } else if (tform[jk] == "loglin") {
                                    if (tform[ij] == "lin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * nonDose_LOGLIN.col(tjk).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_LIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = nonDose_LOGLIN.col(tjk).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_LIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                    } else if (tform[ij] == "plin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * nonDose_LOGLIN.col(tjk).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = nonDose_LOGLIN.col(tjk).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                    }
                                } else if (tform[ij] == "lin") {
                                    if (tform[jk] == "lin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * nonDose_LIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                        RddR.col(p_ijk) = nonDose_LIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                    } else if (tform[jk] == "plin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * nonDose_LIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                        RddR.col(p_ijk) = nonDose_LIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                    }
                                } else if (tform[jk] == "lin") {
                                    if (tform[ij] == "plin") {
                                        Rdd.col(p_ijk) = R.col(0).array() * nonDose_LIN.col(tjk).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = nonDose_LIN.col(tjk).array().pow(- 1).array() * Td0.col(jk_ind).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                    }
                                } else {
                                    Rdd.col(p_ijk) = R.col(0).array() * nonDose_PLIN.col(tjk).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                    RddR.col(p_ijk) = nonDose_PLIN.col(tjk).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                }
                            } else {
                                if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                                    if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose.col(tij).array() * Tdd0.col(p_ijk).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose.col(tij).array() * Tdd0.col(p_ijk).array();
                                    } else if (tform[jk] == "lin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                    } else if (tform[jk] == "plin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                    } else if (tform[jk] == "loglin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose.col(tij).array() * Td0.col(ij_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose.col(tij).array() * Td0.col(ij_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                    }
                                } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                                    if (tform[ij] == "lin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                    } else if (tform[ij] == "plin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                    } else if (tform[ij] == "loglin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose.col(tij).array() * Td0.col(jk_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose.col(tij).array() * Td0.col(jk_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                    }
                                } else if (tform[ij] == "loglin") {
                                    if (tform[jk] == "lin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_PLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_PLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                    } else if (tform[jk] == "plin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_LIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_LIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                    } else if (tform[jk] == "loglin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                                    }
                                } else if (tform[jk] == "loglin") {
                                    if (tform[ij] == "lin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_PLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_PLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                    } else if (tform[ij] == "plin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_LIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_LIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                    }
                                } else if (tform[ij] == "lin") {
                                    if (tform[jk] == "lin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * nonDose_PLIN.col(tij).array() * Tdd0.col(p_ijk).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * nonDose_PLIN.col(tij).array() * Tdd0.col(p_ijk).array();
                                    } else if (tform[jk] == "plin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                    }
                                } else if (tform[jk] == "lin") {
                                    if (tform[ij] == "plin") {
                                        Rdd.col(p_ijk) = TTerm.col(fir).array() * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                        RddR.col(p_ijk) = Te.array().pow(- 1).array() * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                    }
                                }
                            }
                        } else if ((tij == fir) || (tjk == fir)) {
                            if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                                if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                                    Rdd.col(p_ijk) = nonDose.col(tjk).array() * nonDose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                } else if (tform[jk] == "lin") {
                                    Rdd.col(p_ijk) = nonDose_PLIN.col(tjk).array()  * nonDose_LOGLIN.col(tjk).array() * Dose.col(tjk).array() * nonDose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                } else if (tform[jk] == "plin") {
                                    Rdd.col(p_ijk) = nonDose_LIN.col(tjk).array()  * nonDose_LOGLIN.col(tjk).array() * Dose.col(tjk).array() * nonDose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                } else if (tform[jk] == "loglin") {
                                    Rdd.col(p_ijk) = TTerm.col(tjk).array() * nonDose.col(tij).array() * Td0.col(ij_ind).array() * nonDose_LOGLIN.col(tjk).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                }
                            } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                                if (tform[ij] == "lin") {
                                    Rdd.col(p_ijk) = nonDose.col(tjk).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                                } else if (tform[ij] == "plin") {
                                    Rdd.col(p_ijk) = nonDose.col(tjk).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                                } else if (tform[ij] == "loglin") {
                                    Rdd.col(p_ijk) = TTerm.col(tij).array() * nonDose.col(tjk).array() * Td0.col(jk_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                                }
                            } else if (tform[ij] == "loglin") {
                                if (tform[jk] == "lin") {
                                    Rdd.col(p_ijk) = nonDose_PLIN.col(tjk).array()  * nonDose_LOGLIN.col(tjk).array() * Dose.col(tjk).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                                } else if (tform[jk] == "plin") {
                                    Rdd.col(p_ijk) = nonDose_LIN.col(tjk).array()  * nonDose_LOGLIN.col(tjk).array() * Dose.col(tjk).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                                } else if (tform[jk] == "loglin") {
                                    Rdd.col(p_ijk) = TTerm.col(tjk).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * nonDose_LOGLIN.col(tjk).array().pow(- 1).array() * Td0.col(jk_ind).array();
                                }
                            } else if (tform[jk] == "loglin") {
                                if (tform[ij] == "lin") {
                                    Rdd.col(p_ijk) = nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * TTerm.col(tjk).array() * nonDose_LOGLIN.col(tjk).array().pow(- 1).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                } else if (tform[ij] == "plin") {
                                    Rdd.col(p_ijk) = nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * TTerm.col(tjk).array() * nonDose_LOGLIN.col(tjk).array().pow(- 1).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                }
                            } else if (tform[ij] == "lin") {
                                if (tform[jk] == "lin") {
                                    Rdd.col(p_ijk) = nonDose_PLIN.col(tjk).array()  * nonDose_LOGLIN.col(tjk).array() * Dose.col(tjk).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                                } else if (tform[jk] == "plin") {
                                    Rdd.col(p_ijk) = nonDose_LIN.col(tjk).array()  * nonDose_LOGLIN.col(tjk).array() * Dose.col(tjk).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                                }
                            } else if (tform[jk] == "lin") {
                                if (tform[ij] == "plin") {
                                    Rdd.col(p_ijk) = nonDose_PLIN.col(tjk).array()  * nonDose_LOGLIN.col(tjk).array() * Dose.col(tjk).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                                }
                            } else {
                                Rdd.col(p_ijk) = nonDose_LIN.col(tjk).array()  * nonDose_LOGLIN.col(tjk).array() * Dose.col(tjk).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Dose.col(tij).array() * Td0.col(jk_ind).array() * Td0.col(ij_ind).array();
                            }
                        RddR.col(p_ijk) = R.col(0).array().pow(- 1).array() * Rdd.col(p_ijk).array();
                        }
                    }
                }
            }
        }
    } else if ((modelform == "M") || (modelform == "ME") || (((modelform == "A") || (modelform == "PA") || (modelform == "PAE")) && (TTerm.cols() == 1))) {
        MatrixXd TTerm_p = MatrixXd::Zero(TTerm.rows(), TTerm.cols());
        if (modelform == "ME") {
            TTerm_p << TTerm.array() + 1.0;
            TTerm_p.col(fir) = TTerm.col(fir).array();
            Te = TTerm_p.array().rowwise().prod().array();
        } else {
            TTerm_p << TTerm.array();
            Te = TTerm_p.array().rowwise().prod().array();
        }
        R << Te.array();
        Rd = Td0.array();
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (int ij = 0; ij < totalnum; ij++) {
            int tij = term_n[ij];
            if (KeepConstant[ij] + constant_descent[ij] == 0) {
                int ijk = ij - sum(head(KeepConstant, ij));
                if (tform[ij] == "loglin") {
                    Tterm_ratio.col(ijk) = TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array();
                } else if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                    Tterm_ratio.col(ijk) = nonDose.array().col(tij).array();
                } else if (tform[ij] == "lin") {
                    Tterm_ratio.col(ijk) = Dose.array().col(tij).array() * nonDose_PLIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array();
                } else if (tform[ij] == "plin") {
                    Tterm_ratio.col(ijk) = Dose.array().col(tij).array() * nonDose_LIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array();
                }
                Tterm_ratio.col(ijk) = Tterm_ratio.array().col(ijk).array() * TTerm_p.array().col(tij).array().pow(-1).array();
                Rd.col(ijk) = R.col(0).array() * Td0.array().col(ijk).array() * Tterm_ratio.array().col(ijk).array();
                RdR.col(ijk) = Td0.array().col(ijk).array() * Tterm_ratio.array().col(ijk).array();
            }
        }
        R = (R.array().isFinite()).select(R,  - 1);
        Rd = (Rd.array().isFinite()).select(Rd, 0);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (int ijk = 0; ijk < totalnum*(totalnum + 1)/2; ijk++) {
            int ij = 0;
            int jk = ijk;
            while (jk > ij) {
                ij++;
                jk -= ij;
            }
            int tij = term_n[ij];
            int tjk = term_n[jk];
            if (KeepConstant[ij]+KeepConstant[jk] + constant_descent[ij] + constant_descent[jk] == 0) {
                int ij_ind = ij - sum(head(KeepConstant, ij));
                int jk_ind = jk - sum(head(KeepConstant, jk));
                int p_ijk = ij_ind*(ij_ind + 1)/2 + jk_ind;
                if (tij == tjk) {
                    if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                        if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                            Rdd.col(p_ijk) = R.col(0).array()  * Tterm_ratio.col(ij_ind).array() * Tdd0.col(p_ijk).array();  //  both are dose
                            RddR.col(p_ijk) =                    Tterm_ratio.col(ij_ind).array() * Tdd0.col(p_ijk).array();
                        } else {
                            if (tform[jk] == "loglin") {
                                Rdd.col(p_ijk) = R.col(0).array() * Tterm_ratio.col(ij_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array();  //  Dose and loglin
                                RddR.col(p_ijk) =                   Tterm_ratio.col(ij_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array();
                            } else if (tform[jk] == "lin") {
                                Rdd.col(p_ijk) = R.col(0).array() * nonDose_PLIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();  // Dose and lin
                                RddR.col(p_ijk) =                   nonDose_PLIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();
                            } else if (tform[jk] == "plin") {
                                Rdd.col(p_ijk) = R.col(0).array() * nonDose_LIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();  // Dose and plin
                                RddR.col(p_ijk) =                   nonDose_LIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();
                            }
                            Rdd.col(p_ijk) = Rdd.col(p_ijk).array()   * Td0.col(ij_ind).array()  * Td0.col(jk_ind).array();
                            RddR.col(p_ijk) = RddR.col(p_ijk).array() * Td0.col(ij_ind).array()  * Td0.col(jk_ind).array();
                        }
                    } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                        if (tform[ij] == "loglin") {
                            Rdd.col(p_ijk) = R.col(0).array() * Tterm_ratio.col(ij_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array();  //  Dose and loglin
                            RddR.col(p_ijk) =                   Tterm_ratio.col(ij_ind).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array();
                        } else if (tform[ij] == "lin") {
                            Rdd.col(p_ijk) = R.col(0).array() * nonDose_PLIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();  // Dose and lin
                            RddR.col(p_ijk) =                   nonDose_PLIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();
                        } else if (tform[ij] == "plin") {
                            Rdd.col(p_ijk) = R.col(0).array() * nonDose_LIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();  // Dose and plin
                            RddR.col(p_ijk) =                   nonDose_LIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();
                        }
                        Rdd.col(p_ijk) = Rdd.col(p_ijk).array()   * Td0.col(ij_ind).array()  * Td0.col(jk_ind).array();
                        RddR.col(p_ijk) = RddR.col(p_ijk).array() * Td0.col(ij_ind).array()  * Td0.col(jk_ind).array();
                    } else {
                        if (tform[jk] != tform[ij]) {
                            if ((tform[ij] == "loglin") || (tform[jk] == "loglin")) {
                                if ((tform[ij] == "lin") || (tform[jk] == "lin")) {
                                    Rdd.col(p_ijk) = R.col(0).array() * nonDose_PLIN.array().col(tij).array() * Dose.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();  //  loglin and lin
                                    RddR.col(p_ijk) =                   nonDose_PLIN.array().col(tij).array() * Dose.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();
                                } else {
                                    Rdd.col(p_ijk) = R.col(0).array() * nonDose_LIN.array().col(tij).array() * Dose.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();  //  loglin and plin
                                    RddR.col(p_ijk) =                   nonDose_LIN.array().col(tij).array() * Dose.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();
                                }
                            } else {
                                Rdd.col(p_ijk) = R.col(0).array() * nonDose_LOGLIN.array().col(tij).array() * Dose.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();  //  lin and plin
                                RddR.col(p_ijk) =                   nonDose_LOGLIN.array().col(tij).array() * Dose.array().col(tij).array() * TTerm_p.array().col(tij).array().pow(-1).array();
                            }
                            Rdd.col(p_ijk) = Rdd.col(p_ijk).array()   * Td0.col(ij_ind).array()  * Td0.col(jk_ind).array();
                            RddR.col(p_ijk) = RddR.col(p_ijk).array() * Td0.col(ij_ind).array()  * Td0.col(jk_ind).array();
                        } else {
                            Rdd.col(p_ijk) = R.col(0).array() *  Tterm_ratio.col(ij_ind).array() * Tdd0.array().col(p_ijk).array();  //  both are the same subterm
                            RddR.col(p_ijk) =                    Tterm_ratio.col(ij_ind).array() * Tdd0.array().col(p_ijk).array();
                        }
                    }
                } else {
                    //  Two terms
                    Rdd.col(p_ijk) = R.col(0).array() * Tterm_ratio.col(ij_ind).array() * Tterm_ratio.col(jk_ind).array() * Td0.array().col(ij_ind).array() * Td0.array().col(jk_ind).array();
                    RddR.col(p_ijk) =                   Tterm_ratio.col(ij_ind).array() * Tterm_ratio.col(jk_ind).array() * Td0.array().col(ij_ind).array() * Td0.array().col(jk_ind).array();
                }
            }
        }
    } else if (modelform == "GMIX") {
        VectorXd A_vec(TTerm.rows(), 1);
        VectorXd B_vec(TTerm.rows(), 1);
        MatrixXd TTerm_p = TTerm;
        for (int ij = 0; ij < TTerm_p.cols(); ij++) {
            if (ij == fir) {
            } else if (gmix_term[ij] == 1) {
                TTerm_p.col(ij) = TTerm.col(ij).array() + 1;
            }
        }
        A_vec = TTerm_p.block(0, 1, TTerm_p.rows(), TTerm_p.cols() - 1).array().rowwise().prod().array();
        B_vec = TTerm_p.rightCols(TTerm_p.cols() - 1).array().rowwise().sum().array() - TTerm_p.cols() + 2;
        R << TTerm_p.col(0).array() * A_vec.array().pow(gmix_theta).array() * B_vec.array().pow(1-gmix_theta).array();
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (int ij = 0; ij < totalnum; ij++) {
            int tij = term_n[ij];
            if (KeepConstant[ij] + constant_descent[ij] == 0) {
                int ijk = ij - sum(head(KeepConstant, ij));
                VectorXd norm_term = TTerm.col(tij).array();
                // Find the derivative of the term
                if (tform[ij] == "loglin") {
                    norm_term = TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array();
                } else if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                    norm_term = nonDose.array().col(tij).array();
                } else if (tform[ij] == "lin") {
                    norm_term = Dose.array().col(tij).array() * nonDose_PLIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array();
                } else if (tform[ij] == "plin") {
                    norm_term = Dose.array().col(tij).array() * nonDose_LIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array();
                }
                norm_term = norm_term.array() * Td0.col(ijk).array();
                if (tij != fir) {
                    Rd.col(ijk) = R.col(0).array() * norm_term.array() * ((1-gmix_theta) * B_vec.array().pow(- 1).array() + gmix_theta * TTerm_p.col(tij).array().pow(- 1).array()).array();
                    RdR.col(ijk) = norm_term.array() * ((1-gmix_theta) * B_vec.array().pow(- 1).array() + gmix_theta * TTerm_p.col(tij).array().pow(- 1).array()).array();
                } else {
                    Rd.col(ijk) = R.col(0).array() * norm_term.array() *  TTerm_p.col(tij).array().pow(- 1).array();
                    RdR.col(ijk) = norm_term.array() *  TTerm_p.col(tij).array().pow(- 1).array();
                }
            }
        }
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (int ijk = 0; ijk < totalnum*(totalnum + 1)/2; ijk++) {
            int ij = 0;
            int jk = ijk;
            while (jk > ij) {
                ij++;
                jk -= ij;
            }
            int tij = term_n[ij];
            int tjk = term_n[jk];
            if (KeepConstant[ij]+KeepConstant[jk] + constant_descent[ij] + constant_descent[jk] == 0) {
                int ij_ind = ij - sum(head(KeepConstant, ij));
                int jk_ind = jk - sum(head(KeepConstant, jk));
                int p_ijk = ij_ind*(ij_ind + 1)/2 + jk_ind;
                if (tij == tjk) {
                    VectorXd norm_term2 = TTerm.col(tij).array();
                    VectorXd norm_term_ij = TTerm.col(tij).array();
                    VectorXd norm_term_jk = TTerm.col(tij).array();
                    // Find the combined normalized term value
                    if (tform[ij] == "loglin") {
                        if (tform[jk] == "loglin") {
                            norm_term2 = TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Tdd0.col(p_ijk).array();
                        } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                            norm_term2 = nonDose.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        } else if (tform[jk] == "lin") {
                            norm_term2 = Dose.col(tij).array() * nonDose_PLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        } else if (tform[jk] == "plin") {
                            norm_term2 = Dose.col(tij).array() * nonDose_LIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        }
                        norm_term_ij = TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array();
                    } else if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                        if (tform[jk] == "loglin") {
                            norm_term2 = nonDose.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                            norm_term2 = nonDose.array().col(tij).array() * Tdd0.col(p_ijk).array();
                        } else if (tform[jk] == "lin") {
                            norm_term2 = nonDose_PLIN.col(tij).array() * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        } else if (tform[jk] == "plin") {
                            norm_term2 = nonDose_LIN.col(tij).array() * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        }
                        norm_term_ij = nonDose.array().col(tij).array();
                    } else if (tform[ij] == "lin") {
                        if (tform[jk] == "loglin") {
                            norm_term2 = Dose.col(tij).array() * nonDose_PLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                            norm_term2 = nonDose_PLIN.col(tij).array() * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        } else if (tform[jk] == "lin") {
                            norm_term2 = Dose.array().col(tij).array() * nonDose_PLIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array() * Tdd0.col(p_ijk).array();
                        } else if (tform[jk] == "plin") {
                            norm_term2 = Dose.col(tij).array() * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        }
                        norm_term_ij = Dose.array().col(tij).array() * nonDose_PLIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array();
                    } else if (tform[ij] == "plin") {
                        if (tform[jk] == "loglin") {
                            norm_term2 = Dose.col(tij).array() * nonDose_LIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                            norm_term2 = nonDose_LIN.col(tij).array() * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        } else if (tform[jk] == "lin") {
                            norm_term2 = Dose.col(tij).array() * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array() * Td0.col(jk_ind).array();
                        } else if (tform[jk] == "plin") {
                            norm_term2 = Dose.array().col(tij).array() * nonDose_LIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array() * Tdd0.col(p_ijk).array();
                        }
                        norm_term_ij = Dose.array().col(tij).array() * nonDose_LIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array();
                    }
                    if (tform[jk] == "loglin") {
                        norm_term_jk = TTerm.col(tjk).array() * nonDose_LOGLIN.col(tjk).array().pow(- 1).array();
                    } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                        norm_term_jk = nonDose.array().col(tjk).array();
                    } else if (tform[jk] == "lin") {
                        norm_term_jk = Dose.array().col(tjk).array() * nonDose_PLIN.array().col(tjk).array() * nonDose_LOGLIN.array().col(tjk).array();
                    } else if (tform[jk] == "plin") {
                        norm_term_jk = Dose.array().col(tjk).array() * nonDose_LIN.array().col(tjk).array() * nonDose_LOGLIN.array().col(tjk).array();
                    }
                    norm_term_jk = norm_term_jk.array() * Td0.col(jk_ind).array();
                    norm_term_ij = norm_term_ij.array() * Td0.col(ij_ind).array();
                    //
                    if (tij == fir) {
                        Rdd.col(p_ijk) = norm_term2.array() * A_vec.array().pow(gmix_theta).array() * B_vec.array().pow(1-gmix_theta).array();
                    } else {
                        VectorXd C_vec = (1-gmix_theta) * B_vec.array().pow(- 1).array() + gmix_theta * TTerm_p.col(tij).array().pow(- 1).array();
                        Rdd.col(p_ijk) = R.col(0).array() * norm_term_ij.array() * norm_term_jk.array() * ((gmix_theta - 1) * B_vec.array().pow(-2).array() - gmix_theta * TTerm_p.col(tij).array().pow(-2).array()).array() + C_vec.array() * (R.col(0).array() * norm_term2.array() + Rd.col(jk_ind).array() * norm_term_ij.array()).array();
//                        R.col(0).array() * norm_term_ij.array() * norm_term_jk.array() * ((gmix_theta - 1) * B_vec.array().pow(-2).array() - gmix_theta * TTerm_p.col(tij).array().pow(-2).array()).array() + C_vec.array() * (R.col(0).array() * Tdd0.array().col(p_ijk).array() + Rd.col(jk_ind).array() * norm_term_ij.array()).array();
                    }
                } else {
                    VectorXd norm_term_ij = TTerm.col(tij).array();
                    VectorXd norm_term_jk = TTerm.col(tij).array();
                    if (tform[ij] == "loglin") {
                        norm_term_ij = TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array();
                    } else if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                        norm_term_ij = nonDose.array().col(tij).array();
                    } else if (tform[ij] == "lin") {
                        norm_term_ij = Dose.array().col(tij).array() * nonDose_PLIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array();
                    } else if (tform[ij] == "plin") {
                        norm_term_ij = Dose.array().col(tij).array() * nonDose_LIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array();
                    }
                    norm_term_ij = norm_term_ij.array() * Td0.col(ij_ind).array();

                    if (tform[jk] == "loglin") {
                        norm_term_jk = TTerm.col(tjk).array() * nonDose_LOGLIN.col(tjk).array().pow(- 1).array();
                    } else if (Dose_Iden.find(as<string>(tform[jk])) != Dose_Iden.end()) {
                        norm_term_jk = nonDose.array().col(tjk).array();
                    } else if (tform[jk] == "lin") {
                        norm_term_jk = Dose.array().col(tjk).array() * nonDose_PLIN.array().col(tjk).array() * nonDose_LOGLIN.array().col(tjk).array();
                    } else if (tform[jk] == "plin") {
                        norm_term_jk = Dose.array().col(tjk).array() * nonDose_LIN.array().col(tjk).array() * nonDose_LOGLIN.array().col(tjk).array();
                    }
                    norm_term_jk = norm_term_jk.array() * Td0.col(jk_ind).array();
                    //
                    if ((tij == fir) || (tjk == fir)) {
                        if (tij == fir) {
                            Rdd.col(p_ijk) = norm_term_ij.array() * TTerm_p.col(tij).array().pow(- 1).array() * Rd.col(jk_ind).array();
                        } else {
                            Rdd.col(p_ijk) = norm_term_jk.array() * TTerm_p.col(tjk).array().pow(- 1).array() * Rd.col(ij_ind).array();
                        }
                    } else {
                        Rdd.col(p_ijk) = Rd.col(ij_ind).array() * Rd.col(jk_ind).array() * R.col(0).array().pow(-1).array() + (gmix_theta - 1) * R.col(0).array() * B_vec.array().pow(-2).array() * norm_term_ij.array() * norm_term_jk.array();
                    }
                }
                RddR.col(p_ijk) = R.col(0).array().pow(- 1).array() * Rdd.col(p_ijk).array();
            }
        }
    } else {
        throw invalid_argument("Model isn't implemented");
    }
    R =  (R.array().isFinite()).select(R,  - 1);
    Rd = (Rd.array().isFinite()).select(Rd, 0);
    Rdd = (Rdd.array().isFinite()).select(Rdd, 0);
    return;
}

//' Utility function to calculate the risk and risk ratios for gradient method
//'
//' \code{Make_Risks_Gradient} Called to update risk matrices, Splits into cases based on model form, Uses lists of term numbers and types to apply different derivative formulas for gradient method
//' @inheritParams CPP_template
//'
//' @return Updates matrices in place: Risk, Risk ratios
//' @noRd
//
void Make_Risks_Gradient(const string& modelform, const StringVector& tform, const IntegerVector& term_n, const int& totalnum, const int& fir, const MatrixXd& T0, const MatrixXd& Td0, MatrixXd& Te, MatrixXd& R, MatrixXd& Rd, MatrixXd& Dose, MatrixXd& nonDose, MatrixXd& TTerm, MatrixXd& nonDose_LIN, MatrixXd& nonDose_PLIN, MatrixXd& nonDose_LOGLIN, MatrixXd& RdR, const int& nthreads, const IntegerVector& KeepConstant, const IntegerVector& constant_descent, const double gmix_theta, const IntegerVector& gmix_term) {
    set<string> Dose_Iden;  //  list of dose subterms
    Dose_Iden.insert("loglin_top");
    Dose_Iden.insert("loglin_slope");
    Dose_Iden.insert("lin_slope");
    Dose_Iden.insert("lin_int");
    Dose_Iden.insert("quad_slope");
    Dose_Iden.insert("step_slope");
    Dose_Iden.insert("step_int");
    Dose_Iden.insert("lin_quad_slope");
    Dose_Iden.insert("lin_quad_int");
    Dose_Iden.insert("lin_exp_slope");
    Dose_Iden.insert("lin_exp_int");
    Dose_Iden.insert("lin_exp_exp_slope");
    // Reset the derivative values
    Rd = MatrixXd::Constant(Rd.rows(), Rd.cols(), 0.0);
    RdR = MatrixXd::Constant(RdR.rows(), RdR.cols(), 0.0);
    //
    MatrixXd Tterm_ratio = MatrixXd::Constant(Td0.rows(), Td0.cols(), 1.0);
    if (((modelform == "A") || (modelform == "PA") || (modelform == "PAE")) && (TTerm.cols() > 1)) {  //  same process used for all of the additive type models
        Te = TTerm.array().rowwise().sum().array();
        //  computes initial risk and derivatives
        if (modelform == "A") {
            R << Te.array();
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
            #endif
            for (int ij = 0; ij < totalnum; ij++) {
                int tij = term_n[ij];
                if (KeepConstant[ij] + constant_descent[ij] == 0) {
                    int ij_ind = ij - sum(head(KeepConstant, ij));
                    if (tform[ij] == "loglin") {
                        Rd.col(ij_ind) =  TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                    } else if (tform[ij] == "lin") {
                        Rd.col(ij_ind) =  nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() *   Td0.col(ij_ind).array();
                    } else if (tform[ij] == "plin") {
                        Rd.col(ij_ind) =  nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array()  *   Td0.col(ij_ind).array();
                    } else if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                        Rd.col(ij_ind) =  nonDose.col(tij).array() *   Td0.col(ij_ind).array();
                    }
                    RdR.col(ij_ind) = R.col(0).array().pow(- 1).array() * Rd.col(ij_ind).array();
                }
            }
        } else if ((modelform == "PAE") || (modelform == "PA")) {
            Te = Te.array() - TTerm.col(fir).array();
            if (modelform == "PAE") {
                Te = Te.array() + 1;
            }
            R << TTerm.col(fir).array() * Te.array();
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
            #endif
            for (int ij = 0; ij < totalnum; ij++) {
                int tij = term_n[ij];
                if (KeepConstant[ij] + constant_descent[ij] == 0) {
                    int ij_ind = ij - sum(head(KeepConstant, ij));
                    if (tij == fir) {
                        if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                            Rd.col(ij_ind) =  R.col(0).array() * Dose.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                            RdR.col(ij_ind) = Dose.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                        } else if (tform[ij] == "lin") {
                            Rd.col(ij_ind) =  R.col(0).array() * nonDose_LIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                            RdR.col(ij_ind) = nonDose_LIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                        } else if (tform[ij] == "plin") {
                            Rd.col(ij_ind) =  R.col(0).array() * nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                            RdR.col(ij_ind) = nonDose_PLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                        } else if (tform[ij] == "loglin") {
                            Rd.col(ij_ind) =  R.col(0).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                            RdR.col(ij_ind) = nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                        }
                    } else {
                        if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                            Rd.col(ij_ind) =  TTerm.col(fir).array() * nonDose.col(tij).array() * Td0.col(ij_ind).array();
                            RdR.col(ij_ind) = Te.array().pow(- 1).array() * nonDose.col(tij).array() * Td0.col(ij_ind).array();
                        } else if (tform[ij] == "lin") {
                            Rd.col(ij_ind) =  TTerm.col(fir).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array();
                            RdR.col(ij_ind) = Te.array().pow(- 1).array() * nonDose_PLIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array() * Td0.col(ij_ind).array();
                        } else if (tform[ij] == "plin") {
                            Rd.col(ij_ind) =  TTerm.col(fir).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array()  * Td0.col(ij_ind).array();
                            RdR.col(ij_ind) = Te.array().pow(- 1).array() * nonDose_LIN.col(tij).array()  * nonDose_LOGLIN.col(tij).array()  * Td0.col(ij_ind).array();
                        } else if (tform[ij] == "loglin") {
                            Rd.col(ij_ind) =  TTerm.col(fir).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                            RdR.col(ij_ind) = Te.array().pow(- 1).array() * TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array() * Td0.col(ij_ind).array();
                        }
                    }
                }
            }
        }
    } else if ((modelform == "M") || (modelform == "ME") || (((modelform == "A") || (modelform == "PA") || (modelform == "PAE")) && (TTerm.cols() == 1))) {
        MatrixXd TTerm_p = MatrixXd::Zero(TTerm.rows(), TTerm.cols());
        if (modelform == "ME") {
            TTerm_p << TTerm.array() + 1.0;
            TTerm_p.col(fir) = TTerm.col(fir).array();
            Te = TTerm_p.array().rowwise().prod().array();
        } else {
            TTerm_p << TTerm.array();
            Te = TTerm.array().rowwise().prod().array();
        }
        R << Te.array();
        Rd = Td0.array();
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (int ij = 0; ij < totalnum; ij++) {
            int tij = term_n[ij];
            if (KeepConstant[ij] + constant_descent[ij] == 0) {
                int ijk = ij - sum(head(KeepConstant, ij));
                if (tij != fir) {
                    Tterm_ratio.col(ijk) = TTerm.col(tij).array() * TTerm_p.col(tij).array().pow(- 1).array();
                }
                if (tform[ij] == "loglin") {
                    Tterm_ratio.col(ijk) = Tterm_ratio.col(ijk).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array();
                } else if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                    Tterm_ratio.col(ijk) = Tterm_ratio.col(ijk).array() * Dose.col(tij).array().pow(- 1).array();
                } else if (tform[ij] == "lin") {
                    Tterm_ratio.col(ijk) = Tterm_ratio.col(ijk).array() * nonDose_LIN.col(tij).array().pow(- 1).array();
                } else if (tform[ij] == "plin") {
                    Tterm_ratio.col(ijk) = Tterm_ratio.col(ijk).array() * nonDose_PLIN.col(tij).array().pow(- 1).array();
                }
                Rd.col(ijk) = R.col(0).array() * Td0.array().col(ijk).array() * Tterm_ratio.col(ijk).array();
                RdR.col(ijk) = Td0.array().col(ijk).array() * Tterm_ratio.col(ijk).array();
            }
        }
        R = (R.array().isFinite()).select(R,  - 1);
        Rd = (Rd.array().isFinite()).select(Rd, 0);
    } else if (modelform == "GMIX") {
        VectorXd A_vec(TTerm.rows(), 1);
        VectorXd B_vec(TTerm.rows(), 1);
        MatrixXd TTerm_p = TTerm;
        for (int ij = 0; ij < TTerm.cols(); ij++) {
            if (ij == fir) {
            } else if (gmix_term[ij] == 1) {
                TTerm_p.col(ij) = TTerm.col(ij).array() + 1;
            }
        }
        A_vec = TTerm_p.block(0, 1, TTerm_p.rows(), TTerm_p.cols() - 1).array().rowwise().prod().array();
        B_vec = TTerm_p.rightCols(TTerm_p.cols() - 1).array().rowwise().sum().array() - TTerm_p.cols() + 2;
        R << TTerm_p.col(0).array() * A_vec.array().pow(gmix_theta).array() * B_vec.array().pow(1-gmix_theta).array();
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (int ij = 0; ij < totalnum; ij++) {
            int tij = term_n[ij];
            if (KeepConstant[ij] + constant_descent[ij] == 0) {
                int ijk = ij - sum(head(KeepConstant, ij));
                VectorXd norm_term = TTerm.col(tij).array();
                // Find the derivative of the term
                if (tform[ij] == "loglin") {
                    norm_term = TTerm.col(tij).array() * nonDose_LOGLIN.col(tij).array().pow(- 1).array();
                } else if (Dose_Iden.find(as<string>(tform[ij])) != Dose_Iden.end()) {
                    norm_term = nonDose.array().col(tij).array();
                } else if (tform[ij] == "lin") {
                    norm_term = Dose.array().col(tij).array() * nonDose_PLIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array();
                } else if (tform[ij] == "plin") {
                    norm_term = Dose.array().col(tij).array() * nonDose_LIN.array().col(tij).array() * nonDose_LOGLIN.array().col(tij).array();
                }
                norm_term = norm_term.array() * Td0.col(ijk).array();
                if (tij != fir) {
                    Rd.col(ijk) = R.col(0).array() * norm_term.array() * ((1-gmix_theta) * B_vec.array().pow(- 1).array() + gmix_theta * TTerm_p.col(tij).array().pow(- 1).array());
                    RdR.col(ijk) = norm_term.array() * ((1-gmix_theta) * B_vec.array().pow(- 1).array() + gmix_theta * TTerm_p.col(tij).array().pow(- 1).array());
                } else {
                    Rd.col(ijk) = R.col(0).array() * norm_term.array() *  TTerm_p.col(tij).array().pow(- 1).array();
                    RdR.col(ijk) = norm_term.array() *  TTerm_p.col(tij).array().pow(- 1).array();
                }
            }
        }
    } else {
        throw invalid_argument("Model isn't implemented");
    }
    R =  (R.array().isFinite()).select(R,  - 1);
    Rd = (Rd.array().isFinite()).select(Rd, 0);
    return;
}

//' Utility function to calculate the risk, but not derivatives
//'
//' \code{Make_Risks_Single} Called to update risk matrices, Splits into cases based on model form
//' @inheritParams CPP_template
//'
//' @return Updates matrices in place: Risk, Risk ratios
//' @noRd
//
void Make_Risks_Single(const string& modelform, const StringVector& tform, const IntegerVector& term_n, const int& totalnum, const int& fir, const MatrixXd& T0, MatrixXd& Te, MatrixXd& R, MatrixXd& Dose, MatrixXd& nonDose, MatrixXd& TTerm, MatrixXd& nonDose_LIN, MatrixXd& nonDose_PLIN, MatrixXd& nonDose_LOGLIN, const int& nthreads, const IntegerVector& KeepConstant, const double gmix_theta, const IntegerVector& gmix_term) {
    set<string> Dose_Iden;  //  list of dose subterms
    Dose_Iden.insert("loglin_top");
    Dose_Iden.insert("loglin_slope");
    Dose_Iden.insert("lin_slope");
    Dose_Iden.insert("lin_int");
    Dose_Iden.insert("quad_slope");
    Dose_Iden.insert("step_slope");
    Dose_Iden.insert("step_int");
    Dose_Iden.insert("lin_quad_slope");
    Dose_Iden.insert("lin_quad_int");
    Dose_Iden.insert("lin_exp_slope");
    Dose_Iden.insert("lin_exp_int");
    Dose_Iden.insert("lin_exp_exp_slope");
    if (((modelform == "A") || (modelform == "PA") || (modelform == "PAE")) && (TTerm.cols() > 1)) {  //  same process used for all of the additive type models
        Te = TTerm.array().rowwise().sum().array();
        //  computes initial risk and derivatives
        if (modelform == "A") {
            R << Te.array();
        } else if ((modelform == "PAE") || (modelform == "PA")) {
            Te = Te.array() - TTerm.col(fir).array();
            if (modelform == "PAE") {
                Te = Te.array() + 1;
            }
            R << TTerm.col(fir).array() * Te.array();
        }
    } else if ((modelform == "M") || (modelform == "ME") || (((modelform == "A") || (modelform == "PA") || (modelform == "PAE")) && (TTerm.cols() == 1))) {
        MatrixXd TTerm_p = MatrixXd::Zero(TTerm.rows(), TTerm.cols());
        if (modelform == "ME") {
            TTerm_p << TTerm.array() + 1.0;
            TTerm_p.col(fir) = TTerm.col(fir).array();
            Te = TTerm_p.array().rowwise().prod().array();
        } else {
            TTerm_p << TTerm.array();
            Te = TTerm.array().rowwise().prod().array();
        }
        R << Te.array();
        R = (R.array().isFinite()).select(R,  - 1);
    } else if (modelform == "GMIX") {
        VectorXd A_vec(TTerm.rows(), 1);
        VectorXd B_vec(TTerm.rows(), 1);
        for (int ij = 0; ij < TTerm.cols(); ij++) {
            if (ij == fir) {
            } else if (gmix_term[ij] == 1) {
                TTerm.col(ij) = TTerm.col(ij).array() + 1;
            }
        }
        A_vec = TTerm.block(0, 1, TTerm.rows(), TTerm.cols() - 1).array().rowwise().prod().array();
        B_vec = TTerm.rightCols(TTerm.cols() - 1).array().rowwise().sum().array() - TTerm.cols() + 2;
        R << TTerm.col(0).array() * A_vec.array().pow(gmix_theta).array() * B_vec.array().pow(1-gmix_theta).array();
        R = (R.array().isFinite()).select(R,  - 1);
    } else {
        throw invalid_argument("Model isn't implemented");
    }
    R = (R.array().isFinite()).select(R,  - 1);
    return;
}

//' Utility function to calculate the risk and risk ratios for the basic model
//'
//' \code{Make_Risks_Basic} Called to update risk matrices, Splits into cases based on model form, Uses lists of term numbers and types to apply different derivative formulas
//' @inheritParams CPP_template
//'
//' @return Updates matrices in place: Risk, Risk ratios
//' @noRd
//
void Make_Risks_Basic(const int& totalnum, const MatrixXd& T0, MatrixXd& R, MatrixXd& Rd, MatrixXd& Rdd, MatrixXd& RdR, const int& nthreads, const Ref<const MatrixXd>& df0, const IntegerVector& dfc, const IntegerVector& KeepConstant) {
    // Reset the derivative values
    Rd = MatrixXd::Constant(Rd.rows(), Rd.cols(), 0.0);
    Rdd = MatrixXd::Constant(Rdd.rows(), Rdd.cols(), 0.0);
    RdR = MatrixXd::Constant(RdR.rows(), RdR.cols(), 0.0);
    //
    R.col(0) = T0.rowwise().prod();
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (int ij = 0; ij < totalnum; ij++) {
        int df0_c = dfc[ij] - 1;
        if (KeepConstant[ij] == 0) {
            int ijk = ij - sum(head(KeepConstant, ij));
            Rd.col(ijk) = R.col(0).array() * df0.col(df0_c).array();
            RdR.col(ijk) = df0.col(df0_c).array();
        }
    }
    R = (R.array().isFinite()).select(R,  - 1);
    Rd = (Rd.array().isFinite()).select(Rd, 0);
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (int ijk = 0; ijk < totalnum*(totalnum + 1)/2; ijk++) {
        int ij = 0;
        int jk = ijk;
        while (jk > ij) {
            ij++;
            jk -= ij;
        }
        int df0_c = dfc[ij] - 1;
        if (KeepConstant[ij]+KeepConstant[jk] == 0) {
            int ij_ind = ij - sum(head(KeepConstant, ij));
            int jk_ind = jk - sum(head(KeepConstant, jk));
            int p_ijk = ij_ind*(ij_ind + 1)/2 + jk_ind;
            Rdd.col(p_ijk) = Rd.col(jk_ind).array() * df0.col(df0_c).array();
        }
    }
    Rdd = (Rdd.array().isFinite()).select(Rdd, 0);
    return;
}

//' Utility function to calculate the risk and risk ratios
//'
//' \code{Make_Risks_Linear_ERR} Called to update risk matrices, uses the Linear ERR simplification
//' @inheritParams CPP_template
//'
//' @return Updates matrices in place: Risk, Risk ratios
//' @noRd
//
void Make_Risks_Linear_ERR(const StringVector& tform, const IntegerVector& dfc, const Ref<const MatrixXd>& df0, const int& totalnum, MatrixXd& R, MatrixXd& Rd, MatrixXd& Rdd, MatrixXd& nonDose_PLIN, MatrixXd& nonDose_LOGLIN, MatrixXd& RdR, MatrixXd& RddR, const int& nthreads, const IntegerVector& KeepConstant, const IntegerVector& constant_descent) {
    // Reset the derivative values
    Rd = MatrixXd::Constant(Rd.rows(), Rd.cols(), 0.0);
    Rdd = MatrixXd::Constant(Rdd.rows(), Rdd.cols(), 0.0);
    RdR = MatrixXd::Constant(RdR.rows(), RdR.cols(), 0.0);
    RddR = MatrixXd::Constant(RddR.rows(), RddR.cols(), 0.0);
    //
    R = nonDose_PLIN.array() * nonDose_LOGLIN.array();
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (int ij = 0; ij < totalnum; ij++) {
        if (KeepConstant[ij] + constant_descent[ij] == 0) {
            int df0_c = dfc[ij] - 1;
            int ijk = ij - sum(head(KeepConstant, ij));
            if (tform[ij] == "loglin") {
                Rd.col(ijk) = df0.col(df0_c).array() * R.array();
                RdR.col(ijk) = df0.col(df0_c).array();
            } else {
                Rd.col(ijk) = df0.col(df0_c).array() * nonDose_LOGLIN.array();
                RdR.col(ijk) = df0.col(df0_c).array() * nonDose_PLIN.array().pow(-1).array();
            }
        }
    }
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (int ijk = 0; ijk < totalnum*(totalnum + 1)/2; ijk++) {
        int ij = 0;
        int jk = ijk;
        while (jk > ij) {
            ij++;
            jk -= ij;
        }
        if (KeepConstant[ij]+KeepConstant[jk] + constant_descent[ij] + constant_descent[jk] == 0) {
            int ij_ind = ij - sum(head(KeepConstant, ij));
            int jk_ind = jk - sum(head(KeepConstant, jk));
            int p_ijk = ij_ind*(ij_ind + 1)/2 + jk_ind;
            int df0_ij = dfc[ij] - 1;
            int df0_jk = dfc[jk] - 1;
            if (tform[ij] != tform[jk]) {
                Rdd.col(p_ijk) = nonDose_LOGLIN.array() * df0.col(df0_ij).array() * df0.col(df0_jk).array();
                RddR.col(p_ijk) = df0.col(df0_ij).array() * df0.col(df0_jk).array() * nonDose_PLIN.array().pow(-1).array();
            } else {
                if (tform[ij] == "loglin") {
                    Rdd.col(p_ijk) = R.array() * df0.col(df0_ij).array() * df0.col(df0_jk).array();
                    RddR.col(p_ijk) = df0.col(df0_ij).array() * df0.col(df0_jk).array();
                }
            }
        }
    }
    R =  (R.array().isFinite()).select(R,  - 1);
    Rd = (Rd.array().isFinite()).select(Rd, 0);
    Rdd = (Rdd.array().isFinite()).select(Rdd, 0);
    return;
}
