/**
 * @file RcppApi_qsm.cpp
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

// IntELiMon: only the batch QSM (qsf_cpp) and the diameter at a height (qsm_dbh_cpp) are kept from arbor's QSM bindings.
#ifdef USING_R

#include <Rcpp.h>

#include "myomp.h"
#include "arbor.h"
#include "QSMbuilder.h"
#include "RcppApi_wrappers.h"
#include "RcppApi_params.h"

using QSM = arbor::qsm::QSM;
using QSF = arbor::qsm::QSF;

Rcpp::List qsf_cpp(Rcpp::DataFrame scene, double min_height, Rcpp::List params)
{
  PointCloud pc(scene);
  arbor::settings::ArborParameters p = extract_arbor_params(params);
  QSF qsf = arbor::qsm::qsf(pc, min_height, p);

  Rcpp::List output;
  for (const auto& item : qsf.get_qsm_map())
  {
    output[std::to_string(item.first)] = as_dataframe(item.second);
  }

  return output;
}

Rcpp::DataFrame qsm_dbh_cpp(Rcpp::DataFrame df, double d = 1.3)
{
  double xyz[3];
  double n[3];
  double dbh;
  QSM qsm = as_qsm(df);
  dbh = qsm.dbh(d, xyz, n);

  return Rcpp::DataFrame::create(
    Rcpp::Named("dbh") = dbh,
    Rcpp::Named("x")   = xyz[0],
    Rcpp::Named("y")   = xyz[1],
    Rcpp::Named("z")   = xyz[2],
    Rcpp::Named("nx")  = n[0],
    Rcpp::Named("ny")  = n[1],
    Rcpp::Named("nz")  = n[2]
  );
}

#endif
