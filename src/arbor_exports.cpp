/**
 * @file RcppAutoExport.cpp
 * Project: Arbor
 *
 * Copyright (C) 2026 Jean-Romain Roussel (r-lidar) <info @ r-lidar.com>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

// ! This file exist because Rcpp does not export things that are not in root folder.
// Everything is defined in R/RcppApi_*.cpp
#ifdef USING_R

#include <Rcpp.h>
#include "myomp.h"

//[[Rcpp::export(rng = false)]]
int getThreads()
{
  return omp_get_max_threads();
}

// =======================
// PRE-PROCESSING
// =======================

//[[Rcpp::export(rng = false)]]
Rcpp::List default_arbor_params_cpp();

//[[Rcpp::export(rng = false)]]
Rcpp::LogicalVector C_homogeneization(Rcpp::DataFrame df, double res, bool hybrid = true);

//[[Rcpp::export(rng = false)]]
Rcpp::List C_scoped_partition(Rcpp::DataFrame df, double cut, bool fail);

// =======================
// QSM (batch, and diameter at a height)
// =======================

//[[Rcpp::export(rng = false)]]
Rcpp::List qsf_cpp(Rcpp::DataFrame scene, double min_height, Rcpp::List params);

//[[Rcpp::export(rng = false)]]
Rcpp::DataFrame qsm_dbh_cpp(Rcpp::DataFrame df, double d = 1.3);

// ========================
// SEGMENTATION
// ========================

//[[Rcpp::export(rng = false)]]
void segment_ground_cpp(Rcpp::DataFrame core, Rcpp::List params);

//[[Rcpp::export(rng = false)]]
void wood_likelihood_cpp(Rcpp::DataFrame core, Rcpp::List params);

//[[Rcpp::export(rng = false)]]
void segment_semantic_cpp(Rcpp::DataFrame core, Rcpp::List params);

//[[Rcpp::export(rng = false)]]
void segment_instance_cpp(Rcpp::DataFrame core, Rcpp::DataFrame seeds, Rcpp::List params);

//[[Rcpp::export(rng = false)]]
void colorize_trees_cpp(Rcpp::DataFrame core, bool dark);

//[[Rcpp::export(rng = false)]]
void flag_small_trees_cpp(Rcpp::DataFrame core, double max_height);

//[[Rcpp::export(rng = false)]]
void flag_buffer_cpp(Rcpp::DataFrame core, Rcpp::Nullable<Rcpp::DataFrame> seeds, double buffer);

//[[Rcpp::export(rng = false)]]
void flag_buffer_polygon_cpp(Rcpp::DataFrame core, Rcpp::Nullable<Rcpp::DataFrame> seeds, Rcpp::NumericVector x, Rcpp::NumericVector y);

//[[Rcpp::export(rng = false)]]
Rcpp::DataFrame find_seeds_cpp(Rcpp::DataFrame core, Rcpp::List params);

//[[Rcpp::export(rng = false)]]
Rcpp::List C_match_instances(Rcpp::DataFrame df);

//[[Rcpp::export(rng = false)]]
void C_merge_instances(Rcpp::List match_result, Rcpp::DataFrame df);

#endif
