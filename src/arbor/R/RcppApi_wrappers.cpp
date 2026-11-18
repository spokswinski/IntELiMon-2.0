/**
 * @file RcppApi_wrappers.cpp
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

#ifdef USING_R

#include <RcppApi_wrappers.h>

Rcpp::DataFrame as_dataframe(const PointCloud& cloud)
{
  size_t n = cloud.size();

  Rcpp::NumericVector x(n);
  Rcpp::NumericVector y(n);
  Rcpp::NumericVector z(n);

  for (size_t i = 0; i < n; ++i)
  {
    x[i] = cloud.get_x(i);
    y[i] = cloud.get_y(i);
    z[i] = cloud.get_z(i);
  }

  Rcpp::List df_list = Rcpp::List::create(
    Rcpp::_["X"] = x,
    Rcpp::_["Y"] = y,
    Rcpp::_["Z"] = z
  );

  if (cloud.has_treeid())
  {
    Rcpp::IntegerVector treeid(n);
    for (size_t i = 0; i < n; ++i) treeid[i] = cloud.get_treeid(i);
    df_list["treeID"] = treeid;
  }

  if (cloud.has_foliage())
  {
    Rcpp::IntegerVector foliage(n);
    for (size_t i = 0; i < n; ++i) foliage[i] = cloud.get_foliage(i);
    df_list["foliage"] = foliage;
  }

  if (cloud.has_hag())
  {
    Rcpp::NumericVector hag(n);
    for (size_t i = 0; i < n; ++i) hag[i] = cloud.get_hag(i);
    df_list["hag"] = hag;
  }

  if (cloud.has_pwood())
  {
    Rcpp::NumericVector pwood(n);
    for (size_t i = 0; i < n; ++i) pwood[i] = cloud.get_pwood(i);
    df_list["pwood"] = pwood;
  }

  if (cloud.has_passage())
  {
    Rcpp::IntegerVector passage(n);
    for (size_t i = 0; i < n; ++i) passage[i] = cloud.get_passage(i);
    df_list["passage"] = passage;
  }

  Rcpp::DataFrame df(df_list);
  return df;
}

#endif
