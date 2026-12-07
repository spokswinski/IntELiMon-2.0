// Stem finding, point metrics and voxel thinning ported from TreeLS so IntELiMon no longer depends on it.
//
// Source: TreeLS 2.0.5 as installed for production IntELiMon 1.2.1, https://github.com/spokswinski/TreeLS commit ffab91a
// (a fork of https://github.com/tiagodc/TreeLS). Copyright Tiago de Conto, 2020, under the GNU General Public License >= 3.
// The function bodies below are copied unchanged from TreeLS src/classes.hpp, utils.cpp, methods.cpp, algorithms.cpp and
// r_interface.cpp; only the functions production calls are kept, inside namespace treels, with the Rcpp exports renamed.
// This file is therefore GPL >= 3. IntELiMon is licensed under GPL-3 (DESCRIPTION, COPYING), which satisfies that.

// [[Rcpp::depends(RcppArmadillo, RcppEigen, BH)]]
#include <RcppArmadillo.h>
#include <Eigen/Dense>
#include "nabo.h"
#include <boost/functional/hash.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <functional>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using namespace Rcpp;
using namespace std;

namespace treels {

typedef unordered_set<array<unsigned int, 2>, boost::hash< array<unsigned int, 2> > > PixelSet;
typedef unordered_set<array<int, 3>, boost::hash< array<int, 3> > > VoxelSet;

// ---- classes.hpp

class tempContainer{
  public:
    vector<bool> filter;
    vector<unsigned int> counts;
    vector<unsigned int> ids;
    vector<unsigned int> sections;
    vector<double> values;

    tempContainer(unsigned int n){
      setSizes(n);
    };

    void setSizes(unsigned int n){
      filter.resize(n, false);
      counts.resize(n, 0);
      values.resize(n, 0);
      ids.resize(n, 0);
      sections.resize(n, 0);
    };

    void clear(){
      filter.clear();
      filter.shrink_to_fit();
      counts.clear();
      counts.shrink_to_fit();
      ids.clear();
      ids.shrink_to_fit();
      sections.clear();
      sections.shrink_to_fit();
      values.clear();
      values.shrink_to_fit();
    }
};

class Raster{
  public:
    vector< vector<unsigned int> > matrix;
    unsigned int x_dim;
    unsigned int y_dim;
    unsigned int max_count;
    double pixel_size;
    double min_x;
    double max_x;
    double min_y;
    double max_y;
    // IntELiMon fix: TreeLS leaves these unset and treeHough reads min_z for layers that hold no points, to decide whether the
    // stem circle moves up from the layer below. Zero means it does not, which is what the unset value gave on every scan
    // checked, and makes the result the same on every platform.
    double min_z = 0;
    double max_z = 0;

    void setDims(){
      x_dim = abs( ceil( (max_x - min_x) / pixel_size ) );
      y_dim = abs( ceil( (max_y - min_y) / pixel_size ) );
    }

    void setMatrixSize(){
      matrix.resize(x_dim, vector<unsigned int>(y_dim));
    }

    vector<double> absCenter(unsigned int x, unsigned int y){
      double x_cen = min_x + (pixel_size/2) + ( x * pixel_size );
      double y_cen = min_y + (pixel_size/2) + ( y * pixel_size );
      vector<double> xy = {x_cen, y_cen};
      return xy;
    }

    vector<unsigned int> pixPosition(double x, double y){
      unsigned int x_pix = floor( (x - min_x) / pixel_size );
      unsigned int y_pix = floor( (y - min_y) / pixel_size );
      vector<unsigned int> xy = {x_pix, y_pix};
      return xy;
    }

    PixelSet rasterCircle(double radius, double cx, double cy){

      int n_points = ceil( (2 * M_PI * radius) / pixel_size );
      double angle_dist = 2 * M_PI / n_points;
      PixelSet pixels;

      for(double i = 0; i < 2*M_PI; i += angle_dist){
        double x = cos(i)*radius + cx;
        double y = sin(i)*radius + cy;

        vector<unsigned int> pxy = pixPosition(x, y);
        pixels.insert({pxy[0], pxy[1]});
      }

      return pixels;

    }

    void updateMatrix(double x, double y){
      if(x < min_x || x > max_x || y < min_y || y > max_y) return;

      vector<unsigned int> xy = pixPosition(x,y);

      if(xy[0] >= x_dim || xy[1] >= y_dim) return;

      if(++matrix[ xy[0] ][ xy[1] ] > max_count) max_count = matrix[ xy[0] ][ xy[1] ];
    }

    void cleanRadius(double x, double y, double radius){

      max_count = 0;

      if(x < min_x || x > max_x || y < min_y || y > max_y) return;

      vector<unsigned int> pix = pixPosition(x,y);
      vector<double> pixCenter = absCenter(pix[0], pix[1]);
      x = pixCenter[0];
      y = pixCenter[1];

      for(unsigned int i = 0; i < matrix.size(); ++i){
        for(unsigned int j = 0; j < matrix[i].size(); ++j){

          unsigned int* ct = &matrix[i][j];

          if(*ct == 0) continue;

          vector<double> pxy = absCenter(i, j);
          double dist = sqrt( pow( pxy[0] - x ,2) + pow( pxy[1] - y ,2) );

          if(dist > radius)
            *ct = 0;
          else if(*ct > max_count)
            max_count = *ct;

        }
      }
    }

};

// IntELiMon fix: TreeLS leaves these unset, and reads them when a slice gives no circle candidate. With zero votes such a
// circle fails the vote test, as an absent circle should.
class HoughCircle{
  public:
    double x_center = 0;
    double y_center = 0;
    double radius = 0;
    unsigned int n_votes = 0;
};

class HoughCenters{
  public:
    vector<HoughCircle> circles;
    HoughCircle main_circle;
    double avg_x;
    double avg_y;
    double aggregate_radius;
    double low_z;
    double up_z;
    unsigned int tree_id = 0;

    void getCenters(){

      if(circles.empty())
        return;

      double ax = 0;
      double ay = 0;
      main_circle = circles[0];

      for(auto& i : circles){
        ax += i.x_center;
        ay += i.y_center;

        if(i.n_votes > main_circle.n_votes){
          main_circle = i;
        }
      }
      avg_x = ax / circles.size();
      avg_y = ay / circles.size();
    }

};


// Declarations, as in TreeLS utils.hpp and methods.hpp, for functions used before their definitions below
double variance(vector<double>& x);
double vecAngle(vector<double>& a, vector<double>& b);
vector<double> xprod(vector<double>& a, vector<double>& b);
HoughCenters getSingleCenter(Raster* raster, double max_radius, double min_den, unsigned int min_votes);

// ---- utils.cpp
double median(vector<double> x){
  sort(x.begin(), x.end());
  unsigned int i = round(x.size()/2);
  return x[i];
}


vector<unsigned int> sortIndexes(vector<double>& values) {

  vector<unsigned int> idx(values.size());
  iota(idx.begin(), idx.end(), 0);

  sort(idx.begin(), idx.end(), [&values](unsigned int i1, unsigned int i2) {return values[i1] < values[i2];});

  return idx;
}


// statistics
void eigenDecomposition(vector<vector<double> >& cloud, vector<double>* eiVals, vector<vector<double> >* eiVecs){

  arma::mat armaCloud;

  for(unsigned int i = 0; i < cloud.size(); ++i){
    armaCloud.insert_cols(i, arma::vec(cloud[i]));
  }

  arma::mat coeff;
  arma::mat score;
  arma::vec latent;

  arma::princomp(coeff, score, latent, armaCloud);

  *eiVals = arma::conv_to<std::vector<double> >::from(latent);

  *eiVecs = {};
  for(unsigned int i = 0; i < cloud.size(); ++i){
    eiVecs->push_back( arma::conv_to<std::vector<double> >::from(coeff.col(i)) );
  }
}

vector<double> pointDistances(vector<vector<double> >& cloud){
  vector<double> dists;

  if(cloud[0].size() == 1){
    dists = {0};
    return dists;
  }

  for(unsigned int i = 0; i < cloud[0].size(); ++i){
    for(unsigned int j = i+1; j < cloud[0].size(); ++j){
      double sumsq = 0;
      for(unsigned int k = 0; k < cloud.size(); ++k) sumsq += pow(cloud[k][j] - cloud[k][i], 2);
      dists.push_back(sqrt(sumsq));
    }
  }

  return dists;
}

vector<double> nnMetrics(vector<vector<double> >& xyz, vector<bool> which){

      vector<double> eVal3d;
      vector<vector<double> > eVec3d;
      eigenDecomposition(xyz, &eVal3d, &eVec3d);
      vector<double> dists3d = pointDistances(xyz);

      vector<vector<double> > xy = {xyz[0], xyz[1]};
      vector<double> eVal2d;
      vector<vector<double> > eVec2d;
      eigenDecomposition(xy, &eVal2d, &eVec2d);
      vector<double> dists2d = pointDistances(xy);

      vector<double> z = {0,0,1};
      double zmean = accumulate(xyz[2].begin(), xyz[2].end(), 0.0) / xyz[2].size();
      double zmax = *max_element(xyz[2].begin(), xyz[2].end());
      double zmin = *min_element(xyz[2].begin(), xyz[2].end());
      double zsumsq = 0;
      for(auto& pt : xyz[2]) zsumsq += pow( pt - zmean ,2);
      double sumprod = 0;
      for(auto& ev : eVal3d) sumprod += ev * log(ev);
      
      double n_pts = xyz[0].size();
      double min_dist  = *min_element(dists3d.begin(), dists3d.end());
      double max_dist  = *max_element(dists3d.begin(), dists3d.end());
      double mean_dist = accumulate(dists3d.begin(), dists3d.end(), 0.0) / dists3d.size();
      double sd_dist = sqrt(variance(dists3d));
      double linearity = (eVal3d[0] - eVal3d[1]) / eVal3d[0];
      double planarity = (eVal3d[1] - eVal3d[2]) / eVal3d[0];;
      double scattering = eVal3d[2] / eVal3d[0];
      double omnivariance = pow((eVal3d[0] * eVal3d[1] * eVal3d[2]), (1.0/3.0));
      double anisotropy = (eVal3d[0] - eVal3d[2]) / eVal3d[0];
      double eigentropy = -sumprod;
      double eigen_sum_3d = eVal3d[0] + eVal3d[1] + eVal3d[2];
      double surface_variation = eVal3d[2] / eigen_sum_3d;
      double radius_knn_3d = *max_element(dists3d.begin(), dists3d.end()) / 2;
      double density_3d = n_pts / ((4.0/3.0) * M_PI * pow(radius_knn_3d, 3.0));
      double verticality = vecAngle(z, eVec3d[2]);
      double z_range = zmax - zmin;
      double z_sd = sqrt( zsumsq / xyz[2].size() );
      double radius_knn_2d = *max_element(dists2d.begin(), dists2d.end()) / 2;
      double density_2d = n_pts / (M_PI * pow(radius_knn_2d, 2.0));
      double eigen_sum_2d = eVal2d[0] + eVal2d[1];
      double eigen_ratio_2d = eVal2d[1] / eVal2d[0];

      vector<double> metrics = {};
      unsigned int metric_index = 0;

      if(which[metric_index++]) metrics.push_back(n_pts);      
      if(which[metric_index++]) metrics.push_back(min_dist);
      if(which[metric_index++]) metrics.push_back(max_dist);
      if(which[metric_index++]) metrics.push_back(mean_dist);
      if(which[metric_index++]) metrics.push_back(sd_dist);
      if(which[metric_index++]) metrics.push_back(linearity);
      if(which[metric_index++]) metrics.push_back(planarity);
      if(which[metric_index++]) metrics.push_back(scattering);
      if(which[metric_index++]) metrics.push_back(omnivariance);
      if(which[metric_index++]) metrics.push_back(anisotropy);
      if(which[metric_index++]) metrics.push_back(eigentropy);
      if(which[metric_index++]) metrics.push_back(eigen_sum_3d);
      if(which[metric_index++]) metrics.push_back(surface_variation);
      if(which[metric_index++]) metrics.push_back(radius_knn_3d);
      if(which[metric_index++]) metrics.push_back(density_3d);
      if(which[metric_index++]) metrics.push_back(verticality);
      if(which[metric_index++]) metrics.push_back(z_range);
      if(which[metric_index++]) metrics.push_back(z_sd);
      if(which[metric_index++]) metrics.push_back(radius_knn_2d);
      if(which[metric_index++]) metrics.push_back(density_2d);
      if(which[metric_index++]) metrics.push_back(eigen_sum_2d);
      if(which[metric_index++]) metrics.push_back(eigen_ratio_2d);

      for(auto& v : eVal3d){
        if(which[metric_index++]) metrics.push_back(v);
      }

      for(auto& a : eVec3d){
        for(auto& b : a){
          if(which[metric_index++]) metrics.push_back(b);
        }
      }

      return metrics;
}

vector<double> xprod(vector<double>& a, vector<double>& b){

  vector<double> x = {
    a[1]*b[2] - a[2]*b[1],
    a[2]*b[0] - a[0]*b[2],
    a[0]*b[1] - a[1]*b[0]
  };

  return x;
}

double vecAngle(vector<double>& a, vector<double>& b){

  double dotprod = 0;
  double asqsum  = 0;
  double bsqsum  = 0;

  for(unsigned int i = 0; i < a.size(); ++i){
    dotprod += a[i]*b[i];
    asqsum  += a[i]*a[i];
    bsqsum  += b[i]*b[i];
  }

  double ang  = dotprod / ( sqrt(asqsum) * sqrt(bsqsum) );
  double cang = acos(ang) * 180/M_PI;
  return cang;
}

double variance(vector<double>& x){
  double mean = accumulate(x.begin(), x.end(), 0.0) / x.size();
  double var = 0.0;
  for(auto& i : x){
    var += pow(i - mean, 2);
  }
  var /= x.size();
  return var;
}

// conversions
vector<vector<double> > rmatrix2cpp(NumericMatrix& cloud){

  unsigned int ncol = cloud.ncol();
  vector<vector<double> > xyz(ncol);

  for(unsigned int i = 0; i < ncol; ++i){
    NumericMatrix::Column tempcol = cloud( _, i);
    xyz[i].insert(xyz[i].begin(), tempcol.begin(), tempcol.end());
  }

  return xyz;
}

vector<vector<unsigned int> > intmatrix2cpp(NumericMatrix& idxMatrix){

  unsigned int ncol = idxMatrix.ncol();
  vector<vector<unsigned int> > imat(ncol);

  for(unsigned int i = 0; i < ncol; ++i){
    NumericMatrix::Column tempcol = idxMatrix( _, i);
    imat[i].insert(imat[i].begin(), tempcol.begin(), tempcol.end());
  }

  return imat;
}

// point cloud manipulation
vector<bool> voxelFilter(vector<vector<double> >& cloud, double voxel_spacing){

  double& xoffset = cloud[0][0];
  double& yoffset = cloud[1][0];
  double& zoffset = cloud[2][0];

  VoxelSet ledger;
  vector<bool> filter(cloud[0].size());

  for(unsigned int i = 0; i < cloud[0].size(); ++i){

   int nx = floor( (cloud[0][i] - xoffset) / voxel_spacing);
   int ny = floor( (cloud[1][i] - yoffset) / voxel_spacing);
   int nz = floor( (cloud[2][i] - zoffset) / voxel_spacing);

   array<int,3> voxel = {nx, ny, nz};
   filter[i] = ledger.insert(voxel).second;
  }

  cloud.clear();
  cloud.shrink_to_fit();

  return filter;

}

vector<vector<vector<double> > > getChunks(vector<vector<double> >& cloud, vector<unsigned int>& identifier){

  vector<double>& xcol = cloud[0];
  vector<double>& ycol = cloud[1];
  vector<double>& zcol = cloud[2];

  unsigned int minIndex = *min_element(identifier.begin(), identifier.end());
  unsigned int maxIndex = *max_element(identifier.begin(), identifier.end());
  unsigned int nlayers =  maxIndex - minIndex + 1;

  vector<vector<vector<double> > > store(nlayers, vector<vector<double> >(3));

  for(unsigned int i = 0; i < xcol.size(); ++i){

    unsigned int n = identifier[i] - minIndex;

    store[n][0].push_back(xcol[i]);
    store[n][1].push_back(ycol[i]);
    store[n][2].push_back(zcol[i]);
  }

  return store;

}

vector<vector<vector<double> > > getSlices(vector<vector<double> >& cloud, double zmin, double zmax, double zstep){

  vector<double>& xcol = cloud[0];
  vector<double>& ycol = cloud[1];
  vector<double>& zcol = cloud[2];

  unsigned int nlayers = ceil((zmax - zmin) / zstep);
  vector<vector<vector<double> > > store(nlayers, vector<vector<double> >(3));

  for(unsigned int i = 0; i < xcol.size(); ++i){

    double z = zcol[i];
    if(z < zmin || z >= zmax)
      continue;

    unsigned int n = floor((z - zmin) / zstep);

    store[n][0].push_back(xcol[i]);
    store[n][1].push_back(ycol[i]);
    store[n][2].push_back(zcol[i]);
  }

  return store;

}

vector<double> getMinMax(vector<vector<double> >& xyz){

  vector<double> minmax(6);
  minmax[0] = minmax[1] = xyz[0][0];
  minmax[2] = minmax[3] = xyz[1][0];
  minmax[4] = minmax[5] = xyz[2][0];

  for(unsigned int i = 1; i < xyz[0].size(); ++i){

    double x = xyz[0][i];
    double y = xyz[1][i];
    double z = xyz[2][i];

    if(x < minmax[0]) minmax[0] = x; else if(x > minmax[1]) minmax[1] = x;
    if(y < minmax[2]) minmax[2] = y; else if(y > minmax[3]) minmax[3] = y;
    if(z < minmax[4]) minmax[4] = z; else if(z > minmax[5]) minmax[5] = z;
  }

  return minmax;

}


// ---- algorithms.cpp
vector<double> eigenCircle(vector<vector<double> >& cloud){
  unsigned int n = cloud[0].size();

  Eigen::Matrix<double, Eigen::Dynamic, 3> tempMatrix;
  tempMatrix.resize(n, 3);

  Eigen::Matrix<double, Eigen::Dynamic, 1> rhsVector;
  // IntELiMon fix: TreeLS asks for 3 columns of a one-column vector, which only over-allocates; same numbers
  rhsVector.resize(n, 1);

  for(unsigned int i = 0; i < n; ++i){
    tempMatrix(i, 0) = cloud[0][i];
    tempMatrix(i, 1) = cloud[1][i];
    tempMatrix(i, 2) = 1;
    rhsVector(i,0) = pow( tempMatrix(i,0), 2) + pow( tempMatrix(i,1), 2);
  }

  Eigen::Matrix<double, 3, 1> qrDecompose = tempMatrix.colPivHouseholderQr().solve(rhsVector);

  Eigen::Matrix<double, 3, 1> xyr;
  xyr(0,0) =  qrDecompose(0,0) / 2;
  xyr(1,0) =  qrDecompose(1,0) / 2;
  xyr(2,0) =  sqrt( ((pow( qrDecompose(0,0) ,2) + pow( qrDecompose(1,0) ,2)) / 4) + qrDecompose(2,0) );

  double sumOfSquares = 0;
  for(unsigned int i = 0; i < n; ++i){
    double tempX = pow( cloud[0][i] - xyr(0,0) , 2);
    double tempY = pow( cloud[1][i] - xyr(1,0) , 2);
    sumOfSquares += pow( sqrt( tempX + tempY ) - xyr(2,0) , 2);
  }

  double circleError = sqrt(sumOfSquares / n);

  // IntELiMon fix: TreeLS reads xyr(0,1), one past the end of this 3 x 1 vector. In TreeLS's build and in this one that read
  // returns the x centre (checked on known circles and on FLSMR_0420, whose inventory has such a fit), so xyr(0,0) is the same
  // number without the undefined behaviour.
  vector<double> bestFit = { xyr(0,0), xyr(1,0), xyr(2,0), circleError };
  return bestFit;
}

vector<double> ransacCircle(vector<vector<double> >& cloud, unsigned int nSamples, double pConfidence, double pInliers, unsigned int nBest){

  unsigned int kTimes = nBest + 5;
  unsigned int kIterations = kTimes * ceil(log(1 - pConfidence) / log(1 - pow( pInliers, nSamples)));
  vector< vector<double> > allCircles( 4, vector<double>(kIterations) );
  unsigned int best = 0;
  if(kIterations < nBest) nBest = 0;

  Eigen::Matrix<double, Eigen::Dynamic, 3> tempMatrix;
  tempMatrix.resize(nSamples, 3);

  Eigen::Matrix<double, Eigen::Dynamic, 1> rhsVector;
  // IntELiMon fix: TreeLS asks for 3 columns of a one-column vector, which only over-allocates; same numbers
  rhsVector.resize(nSamples, 1);

  for(unsigned int k = 0; k < kIterations; ++k){

    vector<unsigned int> random(nSamples);

    for(unsigned int i = 0; i < random.size(); ++i){
      unsigned int n;
      bool exists;

      do{
        n = floor( R::runif(0, cloud[0].size()) );
        exists = find(begin(random), end(random), n) != end(random);
      }while(exists);

      random[i] = n;

      tempMatrix(i, 0) = cloud[0][n];
      tempMatrix(i, 1) = cloud[1][n];
      tempMatrix(i, 2) = 1;
      rhsVector(i,0) = pow( tempMatrix(i,0), 2) + pow( tempMatrix(i,1), 2);
    }

    Eigen::Matrix<double, 3, 1> qrDecompose = tempMatrix.colPivHouseholderQr().solve(rhsVector);

    Eigen::Matrix<double, 3, 1> xyr;
    xyr(0,0) =  qrDecompose(0,0) / 2;
    xyr(1,0) =  qrDecompose(1,0) / 2;
    xyr(2,0) =  sqrt( ((pow( qrDecompose(0,0) ,2) + pow( qrDecompose(1,0) ,2)) / 4) + qrDecompose(2,0) );

    double sumOfSquares = 0;
    // for(unsigned int i = 0; i < cloud[0].size(); ++i){
    for(auto& i : random){
      double tempX = pow( cloud[0][i] - xyr(0,0) , 2);
      double tempY = pow( cloud[1][i] - xyr(1,0) , 2);
      sumOfSquares += pow( sqrt( tempX + tempY ) - xyr(2,0) , 2);
    }

    double circleError = sqrt(sumOfSquares / cloud[0].size());

    allCircles[0][k] = xyr(0,0);
    allCircles[1][k] = xyr(1,0);
    allCircles[2][k] = xyr(2,0);
    allCircles[3][k] = circleError;

    if(allCircles[3][k] < allCircles[3][best])
      best = k;

  }

  vector<double> bestFit;

  if(nBest > 0){
    // double x = 0.0;
    // double y = 0.0;
    // double rad = 0.0;
    // double err = 0.0;
    unsigned int counter = 0;
    vector<double> x, y, rad, err;

    for(auto& k : sortIndexes(allCircles[3])){
      // x += allCircles[0][k];
      // y += allCircles[1][k];
      // rad += allCircles[2][k];
      // err += allCircles[3][k];

      x.push_back( allCircles[0][k] );
      y.push_back( allCircles[1][k] );
      rad.push_back( allCircles[2][k] );
      err.push_back( allCircles[3][k] );

      if(counter++ > nBest){
        // bestFit = { x / counter, y / counter, rad / counter, err / counter };
        bestFit = { median(x), median(y), median(rad), median(err) };
        break;
      }
    }

  }else{
    bestFit = { allCircles[0][best] , allCircles[1][best] , allCircles[2][best] , allCircles[3][best] };
  }

  return bestFit;

}


// ---- methods.cpp
// convert point cloud slice to raster of point count
Raster getCounts(vector<vector<double> >& slice, double pixel_size){

  vector<double>& xcol = slice[0];
  vector<double>& ycol = slice[1];
  vector<double> minmax = getMinMax(slice);

  Raster ras;
  ras.min_x = minmax[0];
  ras.max_x = minmax[1];
  ras.min_y = minmax[2];
  ras.max_y = minmax[3];
  ras.min_z = minmax[4];
  ras.max_z = minmax[5];

  ras.pixel_size = pixel_size;

  ras.setDims();
  ras.setMatrixSize();
  ras.max_count = 0;

  for(unsigned int i = 0; i < xcol.size(); ++i){
    ras.updateMatrix(xcol[i], ycol[i]);
  }

  return ras;

}

// apply hough transform on Raster object
vector<HoughCenters> getCenters(Raster* raster, double max_radius, double min_den, unsigned int min_votes){

  //count raster properties (&raster)
  unsigned int& x_len = raster->x_dim;
  unsigned int& y_len = raster->y_dim;
  unsigned int min_count = ceil( (raster->max_count)*min_den );

  //empty raster properties (votes)
  Raster empty_raster;
  empty_raster.min_x = raster->min_x - max_radius;
  empty_raster.min_y = raster->min_y - max_radius;
  empty_raster.max_x = raster->max_x + max_radius;
  empty_raster.max_y = raster->max_y + max_radius;
  empty_raster.pixel_size = raster->pixel_size;
  empty_raster.setDims();
  empty_raster.setMatrixSize();

  //get valid pixels
  vector< array<unsigned int,2> > pixels;

  for(unsigned i = 0; i < x_len; ++i){
    for(unsigned j = 0; j < y_len; ++j){
      if(raster->matrix[i][j] >= min_count )
        pixels.push_back( {i,j} );
    }
  }

  //make circles centered in every valid pixel
  vector<HoughCenters> g_circles;
  double inclusionRadius = max_radius * 3;

  for(double rad = raster->pixel_size; rad <= max_radius; rad+=raster->pixel_size){

    vector< vector<unsigned int> > votes = empty_raster.matrix;
    PixelSet pixel_set;

    for(auto& p : pixels){

      vector<double> center = raster->absCenter(p[0], p[1]);
      PixelSet h_circle = empty_raster.rasterCircle(rad, center[0], center[1]);

      for(auto& h : h_circle){
        unsigned int vx = h[0];
        unsigned int vy = h[1];

        if( vx >= votes.size() || vy >= votes[0].size() ) continue;

        votes[ vx ][ vy ]++;

        if(votes[ vx ][ vy ] >= min_votes){
          array<unsigned int, 2> vxy = {vx, vy};
          pixel_set.insert( vxy );
        }
      }
    }

    for(auto& k : pixel_set){
      unsigned int vx = k[0];
      unsigned int vy = k[1];
      vector<double> coor = empty_raster.absCenter(vx, vy);

      HoughCircle hc;
      hc.radius = rad;
      hc.x_center = coor[0];
      hc.y_center = coor[1];
      hc.n_votes = votes[vx][vy];

      // disposable when looking at single circle
      bool newCircle = true;
      for(auto& gc : g_circles){

        double dist = sqrt( pow(hc.x_center - gc.avg_x, 2) + pow(hc.y_center - gc.avg_y, 2) );

        if(dist < inclusionRadius){
          gc.circles.push_back(hc);
          newCircle = false;
          break;
        }
      }

      if(newCircle){
        HoughCenters g_cen;
        g_cen.circles = {hc};
        g_cen.avg_x = hc.x_center;
        g_cen.avg_y = hc.y_center;
        g_cen.low_z = raster->min_z;
        g_cen.up_z = raster->max_z;
        g_cen.aggregate_radius = inclusionRadius;
        g_circles.push_back(g_cen);
      }
    }
  }

  for(auto& i : g_circles) i.getCenters();

  return g_circles;

}

// hough transform for a single cylinder's point cloud
HoughCenters getSingleCenter(Raster* raster, double max_radius, double min_den, unsigned int min_votes){

  //count raster properties (&raster)
  unsigned int& x_len = raster->x_dim;
  unsigned int& y_len = raster->y_dim;
  unsigned int min_count = ceil( (raster->max_count)*min_den );

  //empty raster properties (votes)
  Raster empty_raster;
  empty_raster.min_x = raster->min_x - max_radius;
  empty_raster.min_y = raster->min_y - max_radius;
  empty_raster.max_x = raster->max_x + max_radius;
  empty_raster.max_y = raster->max_y + max_radius;
  empty_raster.pixel_size = raster->pixel_size;
  empty_raster.setDims();
  empty_raster.setMatrixSize();

  //get valid pixels
  vector< array<unsigned int,2> > pixels;

  for(unsigned i = 0; i < x_len; ++i){
    for(unsigned j = 0; j < y_len; ++j){
      if(raster->matrix[i][j] >= min_count )
        pixels.push_back( {i,j} );
    }
  }

  //make circles centered in every valid pixel
  HoughCenters circle_candidates;
  circle_candidates.low_z = raster->min_z;
  circle_candidates.up_z = raster->max_z;

  for(double rad = raster->pixel_size; rad <= max_radius; rad+=raster->pixel_size){

    vector< vector<unsigned int> > votes = empty_raster.matrix;
    PixelSet pixel_set;

    for(auto& p : pixels){

      vector<double> center = raster->absCenter(p[0], p[1]);
      PixelSet h_circle = empty_raster.rasterCircle(rad, center[0], center[1]);

      for(auto& h : h_circle){
        unsigned int vx = h[0];
        unsigned int vy = h[1];

        if( vx >= votes.size() || vy >= votes[0].size() ) continue;

        votes[ vx ][ vy ]++;

        if(votes[ vx ][ vy ] >= min_votes){
          array<unsigned int, 2> vxy = {vx, vy};
          pixel_set.insert( vxy );
        }
      }
    }

    for(auto& k : pixel_set){
      unsigned int vx = k[0];
      unsigned int vy = k[1];
      vector<double> coor = empty_raster.absCenter(vx, vy);

      HoughCircle hc;
      hc.radius = rad;
      hc.x_center = coor[0];
      hc.y_center = coor[1];
      hc.n_votes = votes[vx][vy];

      circle_candidates.circles.push_back(hc);
    }
  }

  circle_candidates.getCenters();

  return circle_candidates;

}

// assign tree IDs to tree position point (from Raster) stacks
void assignTreeId(vector<HoughCenters>& disks, double distmax, double countDensity, unsigned int minLayers){

    unsigned maxCount = 0;
    for(auto& i : disks){
      unsigned tempSize = i.circles.size();
      if(maxCount < tempSize){
        maxCount = tempSize;
      }
    }

    unsigned mincount = maxCount * countDensity;

    vector<HoughCenters>::iterator dsk;
    dsk = disks.begin();

    unsigned id = 1;
    while(dsk != disks.end()){

      if(dsk->tree_id > 0 || dsk->circles.size() < mincount ){
        dsk++;
        continue;
      }

      dsk->tree_id = id++;
      double x = dsk->main_circle.x_center;
      double y = dsk->main_circle.y_center;

      vector<HoughCenters>::iterator dsk2;
      dsk2 = disks.begin();

      while(dsk2 != disks.end()){

        if(dsk2->tree_id > 0 || dsk2->circles.size() < mincount ){
          dsk2++;
          continue;
        }

        double x2 = dsk2->main_circle.x_center;
        double y2 = dsk2->main_circle.y_center;

        double euclidean = sqrt( pow(x - x2, 2) + pow(y - y2, 2) );

        if(euclidean < distmax){
          dsk2->tree_id = dsk->tree_id;
        }

        dsk2++;
      }
      dsk++;
    }

    vector<unsigned int> treeStacks(id, 0);
    for(auto& i : disks){
      unsigned index = i.tree_id;
      if(index > 0) treeStacks[index]++;
    }

    for(auto& dsk : disks){
      unsigned index = dsk.tree_id;
      unsigned indexCount = treeStacks[index];
      if(indexCount < minLayers) dsk.tree_id = 0;
    }

}

// single tree stem points detection
vector<HoughCenters> treeHough(vector<vector<double> >& cppCloud, double h1, double h2, double hstep, double radius, double pixel, double density, unsigned int votes){

  vector<double> bbox = getMinMax(cppCloud);
  vector<vector<double> > cloudSegment = getSlices(cppCloud, h1, h2, h2-h1)[0];

  if(cloudSegment[0].empty()){
    vector<HoughCenters> noPoints;
    return noPoints;
  }

  Raster raster = getCounts(cloudSegment, pixel);

  HoughCircle circle = getSingleCenter(&raster, radius, density, votes).main_circle;

  cloudSegment.clear();
  cloudSegment.shrink_to_fit();

  Raster startLayer;
  startLayer.min_x = bbox[0];
  startLayer.max_x = bbox[1];
  startLayer.min_y = bbox[2];
  startLayer.max_y = bbox[3];
  startLayer.pixel_size = pixel;
  startLayer.max_count = 0;
  startLayer.setDims();
  startLayer.setMatrixSize();

  unsigned int nLayers = ceil(bbox[5] / hstep);
  vector<Raster> treeRasters(nLayers, startLayer);

  for(unsigned int i = 0; i < cppCloud[0].size(); ++i){

    double x = cppCloud[0][i];
    double y = cppCloud[1][i];
    double z = cppCloud[2][i];

    if(z < 0) continue;

    unsigned int ptLayer = floor(z / hstep);
    // IntELiMon fix: TreeLS writes a point whose z / hstep is a whole number equal to nLayers (the tree's top point, at most) one
    // past the end of treeRasters, which is undefined behaviour and can crash, most often when trees run in parallel. No layer
    // ever held that point, so skipping it gives TreeLS's output whenever its stray write does no harm.
    if(ptLayer >= nLayers) continue;
    Raster* alias = &treeRasters[ptLayer];

    if(alias->max_count == 0)
      alias->min_z = alias->max_z = z;
    else if(z < alias->min_x)
      alias->min_z = z;
    else if(z > alias->max_z)
      alias->max_z = z;

    alias->updateMatrix(x,y);
  }

  vector<HoughCenters> treeEstimates( treeRasters.size() );
  for(unsigned int i = 0; i < treeRasters.size(); ++i){

    if(circle.n_votes < votes) break;

    Raster* alias = &treeRasters[i];

    alias->cleanRadius(circle.x_center, circle.y_center, circle.radius + pixel*2);

    if(alias->max_count <= votes){
      if(i == 0)
        treeEstimates[i].main_circle = circle;
      else
        treeEstimates[i] = treeEstimates[i-1];
    }else
      treeEstimates[i] = getSingleCenter(alias, circle.radius + pixel*2, density , votes);

    if(alias->min_z > h2)
      circle = treeEstimates[i].main_circle;

  }

  return treeEstimates;

}

vector<vector<double> > pointMetrics(vector<vector<double> >& cloud, vector<vector<unsigned int> >& idx, vector<bool> which_metrics){

  unsigned int ncol = idx.size();
  unsigned int nrow = idx[0].size();

  vector<vector<double> > out;
  for(unsigned int i = 0; i < nrow; ++i){

    vector<vector<double> > xyz(3);

    for(unsigned int j = 0; j < ncol; ++j){

      int cell = idx[j][i];
      if(cell-- == 0) break;

      xyz[0].push_back( cloud[0][cell] );
      xyz[1].push_back( cloud[1][cell] );
      xyz[2].push_back( cloud[2][cell] );
    }

    if(xyz[0].size() < 3){
      out.push_back({0});
    }else{
      vector<double> metrics = nnMetrics(xyz, which_metrics);
      out.push_back(metrics);
    }
  }

  return out;
}

vector<unsigned int> treeIdsFromMap(vector<vector<double> >& xy, vector<vector<double> >& xymap, vector<unsigned int> ids, double length, bool circle){

  vector<unsigned int> treeIds( xy[0].size() );

  for(unsigned int i = 0; i < xy[0].size(); ++i){
    double x = xy[0][i];
    double y = xy[1][i];

    for(unsigned int j = 0; j < ids.size(); ++j){
      double xref = xymap[0][j];
      double yref = xymap[1][j];

      bool isInside = false;
      if(circle){
        double dist = sqrt( pow(x - xref, 2) + pow(y - yref, 2) );
        isInside = dist < length;
      }else{
        double xdist = abs(x - xref);
        double ydist = abs(y - yref);
        isInside = xdist < (length/2) && ydist < (length/2);
      }

      if(isInside){
        treeIds[i] = ids[j];
        break;
      }
    }
  }

  return treeIds;
}


// ---- r_interface.cpp

// export tree positions point stack
List exportTreeMap(vector<HoughCenters>& coordinates){

  vector<double> xout;
  vector<double> yout;
  vector<double> zout;
  vector<double> radii;
  vector<bool> keyFlag;
  vector<bool> treeFlag;
  vector<unsigned short int> votes;
  vector<unsigned int> treeId;
  vector<unsigned int> discId;
  // vector<unsigned int> nPoints;

  unsigned int diskCounter = 1;
  unsigned int maxId = 0;

  for(auto& point : coordinates){

    if(point.tree_id == 0)
      continue;

    if(point.tree_id > maxId)
      maxId = point.tree_id;

    double z = (point.low_z + point.up_z)/2;

    // main point
    xout.push_back(point.main_circle.x_center);
    yout.push_back(point.main_circle.y_center);
    zout.push_back(z);

    radii.push_back(point.main_circle.radius);
    votes.push_back(point.main_circle.n_votes);
    treeId.push_back(point.tree_id);
    // nPoints.push_back(point.circles.size());
    discId.push_back(diskCounter);
    keyFlag.push_back(true);
    treeFlag.push_back(false);

    // other candidates
    for(auto& c_point : point.circles){

      xout.push_back(c_point.x_center);
      yout.push_back(c_point.y_center);
      zout.push_back(z);

      radii.push_back(c_point.radius);
      votes.push_back(c_point.n_votes);
      treeId.push_back(point.tree_id);
      // nPoints.push_back(point.circles.size());
      discId.push_back(diskCounter);
      keyFlag.push_back(false);
      treeFlag.push_back(false);
    }
    diskCounter++;
  }

  vector<double> xSums(maxId, 0);
  vector<double> ySums(maxId, 0);
  vector<unsigned int> counters(maxId, 0);

  for(auto& point : coordinates){

    if(point.tree_id == 0)
      continue;

    xSums[point.tree_id-1] += point.main_circle.x_center;
    ySums[point.tree_id-1] += point.main_circle.y_center;
    counters[point.tree_id-1]++;
  }

  for(unsigned int i = 0; i < maxId; ++i){

    if(counters[i] == 0)
      continue;

    double mainX = xSums[i] / counters[i];
    double mainY = ySums[i] / counters[i];

    xout.push_back(mainX);
    yout.push_back(mainY);
    zout.push_back(0);

    radii.push_back(0);
    votes.push_back(0);
    treeId.push_back(i+1);
    // nPoints.push_back(0);
    discId.push_back(0);
    keyFlag.push_back(true);
    treeFlag.push_back(true);
  }

  List out;
  out["X"] = xout;
  xout.clear();
  xout.shrink_to_fit();

  out["Y"] = yout;
  yout.clear();
  yout.shrink_to_fit();

  out["Z"] = zout;
  zout.clear();
  zout.shrink_to_fit();

  out["Intensity"] = votes;
  votes.clear();
  votes.shrink_to_fit();

  out["PointSourceID"] = discId;
  discId.clear();
  discId.shrink_to_fit();

  out["Keypoint_flag"] = keyFlag;
  keyFlag.clear();
  keyFlag.shrink_to_fit();

  out["Radii"] = radii;
  radii.clear();
  radii.shrink_to_fit();

  out["TreeID"] = treeId;
  treeId.clear();
  treeId.shrink_to_fit();

  out["TreePosition"] = treeFlag;
  treeFlag.clear();
  treeFlag.shrink_to_fit();

  // out["n"] = nPoints;

  return out;
}

} // namespace treels

// ---- Rcpp exports, as TreeLS r_interface.cpp thinCloud, pointMetricsCpp, stackMap, treeIdsFromMap, houghStemPlot and cppCircleFit

// [[Rcpp::export(.tls_stack_map)]]
List tls_stack_map(NumericMatrix& las, double hmin=1, double hmax=3, double hstep=0.5, double pixel=0.025, double rad_max=0.25, double min_den=0.1, unsigned int min_votes = 3){
  using namespace treels;
  vector<HoughCenters> treeMap;
  vector<vector<double> > cloud = rmatrix2cpp(las);
  vector<vector<vector<double> > > fullStack = getSlices(cloud, hmin, hmax, hstep);
  for(auto& stack : fullStack){
    if(stack[0].empty())
      continue;
    Raster ras = getCounts(stack, pixel);
    vector<HoughCenters> tempMap = getCenters(&ras, rad_max, min_den, min_votes);
    treeMap.insert(treeMap.end(), tempMap.begin(), tempMap.end());
  }
  unsigned int nlayers = 0.75 * (hmax - hmin) / hstep;
  assignTreeId(treeMap, rad_max, min_den, nlayers);
  return exportTreeMap(treeMap);
}

// Tree IDs as TreeLS treeIdsFromMap, reading the coordinate columns directly and running in parallel. Each point takes the ID of
// the first map position, in map order, whose patch contains it, so the result does not depend on threads.
// [[Rcpp::export(.tls_tree_ids_xy)]]
NumericVector tls_tree_ids_xy(NumericVector X, NumericVector Y, NumericVector mapX, NumericVector mapY, NumericVector uniqueIds,
                              double length, bool circle, int threads = 1){
  R_xlen_t n = X.size();
  NumericVector treeIds(n);
  vector<unsigned int> ids = Rcpp::as< vector<unsigned int> >(uniqueIds);
  const double* x = X.begin(); const double* y = Y.begin(); const double* mx = mapX.begin(); const double* my = mapY.begin();
  double* out = treeIds.begin();
  int nm = ids.size();
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(threads)
  #endif
  for(R_xlen_t i = 0; i < n; ++i){
    unsigned int found = 0;
    for(int j = 0; j < nm; ++j){
      bool isInside;
      if(circle){
        double dist = sqrt( pow(x[i] - mx[j], 2) + pow(y[i] - my[j], 2) );
        isInside = dist < length;
      }else{
        isInside = abs(x[i] - mx[j]) < (length/2) && abs(y[i] - my[j]) < (length/2);
      }
      if(isInside){ found = ids[j]; break; }
    }
    out[i] = found;
  }
  return treeIds;
}

// Stem points as TreeLS houghStemPlot, from coordinate vectors, with the trees and the points classified in parallel. Trees keep
// their order and each point takes the first tree, in that order, that claims it, so the result does not depend on threads.
// [[Rcpp::export(.tls_hough_stem_xyz)]]
List tls_hough_stem_xyz(NumericVector X, NumericVector Y, NumericVector Z, NumericVector ptIds, double h1 = 1, double h2 = 3,
                        double hstep = 0.5, double radius = 0.25, double pixel = 0.025, double density = 0.1, unsigned int votes = 3,
                        int threads = 1){
  using namespace treels;
  size_t n = X.size();
  vector<vector<double> > cloud(3);
  cloud[0].assign(X.begin(), X.end()); cloud[1].assign(Y.begin(), Y.end()); cloud[2].assign(Z.begin(), Z.end());
  vector<unsigned int> pointIds = Rcpp::as< vector<unsigned int> >(ptIds);
  vector<vector<vector<double> > > treeList = getChunks(cloud, pointIds);
  pointIds.clear(); pointIds.shrink_to_fit();

  vector<vector<HoughCenters> > perTree(treeList.size());
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
  #endif
  for(int t = 0; t < (int)treeList.size(); ++t){
    if(treeList[t][0].empty()) continue;
    perTree[t] = treeHough(treeList[t], h1, h2, hstep, radius, pixel, density, votes);
    vector<vector<double> >().swap(treeList[t]);
  }
  vector<vector<HoughCenters> > denoisedTrees;
  for(auto& d : perTree) if(!d.empty()) denoisedTrees.push_back(std::move(d));

  LogicalVector stem(n);
  NumericVector segment(n), rad(n), vote(n);
  int* st = LOGICAL(stem); double* sg = segment.begin(); double* rd = rad.begin(); double* vt = vote.begin();
  const double* x = cloud[0].data(); const double* y = cloud[1].data(); const double* z = cloud[2].data();
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(threads)
  #endif
  for(long long i = 0; i < (long long)n; ++i){
    if(z[i] < 0) continue;
    unsigned int ptLayer = floor(z[i] / hstep);
    for(auto& tree : denoisedTrees){
      if(tree.size() <= ptLayer) continue;
      const HoughCircle* c = &tree[ptLayer].main_circle;
      if(c->n_votes < votes) continue;
      double dist = sqrt( pow(x[i] - c->x_center, 2) + pow(y[i] - c->y_center, 2) );
      if(dist < c->radius + pixel*2){
        st[i] = TRUE;
        rd[i] = c->radius;
        vt[i] = c->n_votes;
        sg[i] = ptLayer + 1;
        break;
      }
    }
  }
  return List::create(Named("Stem") = stem, Named("Segment") = segment, Named("Radius") = rad, Named("Votes") = vote);
}

// Only the two methods production reaches: "ransac", and "qr" when a slice has too few points for RANSAC
// [[Rcpp::export(.tls_circle_fit)]]
SEXP tls_circle_fit(NumericMatrix& las, std::string method = "qr", unsigned int n = 5, double p = 0.99, double inliers = 0.8, unsigned int nbest = 0){
  vector<vector<double> > cloud = treels::rmatrix2cpp(las);
  vector<double> pars = {0};
  if(method == "qr"){
    pars = treels::eigenCircle(cloud);
  }else if(method == "ransac"){
    pars = treels::ransacCircle(cloud, n, p, inliers, nbest);
  }else{
    Rcpp::stop("circle fit method must be 'ransac' or 'qr'");
  }
  return wrap( pars );
}

// ---- IntELiMon additions (not from TreeLS)

// Widest distance between two of the given points, from their convex hull (monotone chain)
static double hull_span(vector<array<double, 2> > p){
  size_t n = p.size();
  if(n < 2) return 0;
  sort(p.begin(), p.end());
  p.erase(unique(p.begin(), p.end()), p.end());
  n = p.size();
  if(n < 2) return 0;
  auto cross = [](const array<double, 2>& o, const array<double, 2>& a, const array<double, 2>& b){
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
  };
  vector<array<double, 2> > h(2 * n);
  size_t k = 0;
  for(size_t i = 0; i < n; ++i){
    while(k >= 2 && cross(h[k-2], h[k-1], p[i]) <= 0) k--;
    h[k++] = p[i];
  }
  for(size_t i = n - 1, t = k + 1; i > 0; --i){
    while(k >= t && cross(h[k-2], h[k-1], p[i-1]) <= 0) k--;
    h[k++] = p[i-1];
  }
  h.resize(k - 1);
  double best = 0;
  for(size_t i = 0; i < h.size(); ++i)
    for(size_t j = i + 1; j < h.size(); ++j)
      best = max(best, hypot(h[i][0] - h[j][0], h[i][1] - h[j][1]));
  return best;
}

// Widest distance across the largest group of points connected through cells of the given size (8-neighbour)
// Connected groups of points: points in the same or neighbouring cells of a grid with the given cell size share a group.
// group holds a root cell per point, and count the points per root, as indexed by root.
static void cluster_roots(NumericVector x, NumericVector y, double cell, vector<int>& group, vector<int>& count){
  int n = x.size();
  double x0 = *min_element(x.begin(), x.end()), y0 = *min_element(y.begin(), y.end());
  unordered_map<long long, int> cells;
  vector<long long> key(n);
  for(int i = 0; i < n; ++i){
    long long ci = (long long)floor((x[i] - x0) / cell), cj = (long long)floor((y[i] - y0) / cell);
    key[i] = ci * 1000003LL + cj;
    if(!cells.count(key[i])) { int id = cells.size(); cells[key[i]] = id; }
  }
  vector<int> parent(cells.size());
  iota(parent.begin(), parent.end(), 0);
  std::function<int(int)> root = [&](int a){ while(parent[a] != a) a = parent[a] = parent[parent[a]]; return a; };
  for(auto& c : cells){
    long long ci = c.first / 1000003LL, cj = c.first % 1000003LL;
    for(int di = -1; di <= 1; ++di) for(int dj = -1; dj <= 1; ++dj){
      auto f = cells.find((ci + di) * 1000003LL + (cj + dj));
      if(f != cells.end()){ int a = root(c.second), b = root(f->second); if(a != b) parent[a] = b; }
    }
  }
  count.assign(cells.size(), 0);
  group.assign(n, 0);
  for(int i = 0; i < n; ++i){ group[i] = root(cells[key[i]]); count[group[i]]++; }
}

// [[Rcpp::export(.tls_cluster_span)]]
double tls_cluster_span(NumericVector x, NumericVector y, double cell = 0.02){
  int n = x.size();
  if(n < 2) return 0;
  vector<int> group, count;
  cluster_roots(x, y, cell, group, count);
  int big = max_element(count.begin(), count.end()) - count.begin();
  vector<array<double, 2> > p;
  for(int i = 0; i < n; ++i) if(group[i] == big) p.push_back({x[i], y[i]});
  return hull_span(p);
}

// Group number per point, 1 for the largest group of connected points, 2 for the next largest, and so on
// [[Rcpp::export(.tls_cluster_groups)]]
IntegerVector tls_cluster_groups(NumericVector x, NumericVector y, double cell = 0.02){
  int n = x.size();
  IntegerVector out(n, 1);
  if(n < 2) return out;
  vector<int> group, count;
  cluster_roots(x, y, cell, group, count);
  vector<int> roots;
  for(int r = 0; r < (int)count.size(); ++r) if(count[r] > 0) roots.push_back(r);
  stable_sort(roots.begin(), roots.end(), [&](int a, int b){ return count[a] > count[b]; });
  vector<int> rank(count.size(), 0);
  for(int k = 0; k < (int)roots.size(); ++k) rank[roots[k]] = k + 1;
  for(int i = 0; i < n; ++i) out[i] = rank[group[i]];
  return out;
}

// Point metrics as TreeLS pointMetrics/nnMetrics, giving the same numbers, but computing only the requested metrics, in parallel,
// and writing straight into preallocated output columns. TreeLS computes both eigen decompositions and both sets of pairwise
// distances for every point whatever is asked for, and returns one R vector per point. A point with fewer than 3 neighbours gets 0
// for every metric, and NaN or infinite values become 0, as in TreeLS.

struct MetricFlags {
  vector<bool> w;
  bool need3d, needD3, need2d, needD2;
  explicit MetricFlags(const vector<bool>& which) : w(which) {
    auto any = [&](std::initializer_list<int> ids){ for(int i : ids) if(w[i]) return true; return false; };
    need3d = any({5,6,7,8,9,10,11,12,15,22,23,24,25,26,27,28,29,30,31,32,33});
    needD3 = any({1,2,3,4,13,14});
    need2d = any({20,21});
    needD2 = any({18,19});
  }
};

// One thread's working memory for metrics_row, reused from point to point. Allocating these for every point, as TreeLS does,
// makes the threads queue for the memory allocator.
struct MetricScratch {
  arma::mat X, score, U, V;
  arma::vec s;
  vector<double> zv = {0, 0, 1}, normal = vector<double>(3, 0), m = vector<double>(34, 0);
};

// Eigenvalues and eigenvectors of the first d coordinates of a neighbourhood, as TreeLS eigenDecomposition, which calls
// arma::princomp(coeff, score, latent, cloud). This runs princomp's own steps (Armadillo op_princomp::direct_princomp: centre,
// svd_econ, scale, square) on reused matrices, and leaves out its projection of the points, which TreeLS never reads, so the
// numbers are the same. vals gets d values; vecs gets vector i at vecs[i * d .. i * d + d - 1]. Returns false for the cases
// princomp treats differently (no more points than dimensions, or a failed decomposition), which the caller sends to
// eigenDecomposition itself.
static bool princomp_values(MetricScratch& w, const vector<vector<double> >& cloud, unsigned int d, double* vals, double* vecs){
  const arma::uword n = cloud[0].size();
  if(n <= d) return false;
  w.X.set_size(n, d);
  for(unsigned int c = 0; c < d; ++c) std::copy(cloud[c].begin(), cloud[c].end(), w.X.colptr(c));
  w.score = w.X;  w.score.each_row() -= arma::mean(w.X);
  if(!arma::svd_econ(w.U, w.s, w.V, w.score)) return false;
  w.s /= std::sqrt( double(n - 1) );
  for(unsigned int i = 0; i < d; ++i){
    vals[i] = w.s[i] * w.s[i];
    for(unsigned int r = 0; r < d; ++r) vecs[i * d + r] = w.V(r, i);
  }
  return true;
}

// Metrics of one neighbourhood, written to cols[..][row]; the formulas are those of TreeLS nnMetrics
static void metrics_row(vector<vector<double> >& xyz, const MetricFlags& f, vector<double*>& cols, size_t row, MetricScratch& w){
  int nout = cols.size();
  if(xyz[0].size() < 3){
    for(int k = 0; k < nout; ++k) cols[k][row] = 0;
    return;
  }
  double eVal3d[3] = {0, 0, 0}, eVal2d[2] = {0, 0}, eVec3d[9], eVec2d[4];
  vector<double> dists3d, dists2d;
  if(f.need3d && !princomp_values(w, xyz, 3, eVal3d, eVec3d)){
    vector<double> vals; vector<vector<double> > vecs;
    treels::eigenDecomposition(xyz, &vals, &vecs);
    for(int i = 0; i < 3; ++i){ eVal3d[i] = vals[i]; for(int r = 0; r < 3; ++r) eVec3d[i * 3 + r] = vecs[i][r]; }
  }
  if(f.needD3) dists3d = treels::pointDistances(xyz);
  if(f.need2d && !princomp_values(w, xyz, 2, eVal2d, eVec2d)){
    vector<vector<double> > xy = {xyz[0], xyz[1]};
    vector<double> vals; vector<vector<double> > vecs;
    treels::eigenDecomposition(xy, &vals, &vecs);
    for(int i = 0; i < 2; ++i) eVal2d[i] = vals[i];
  }
  if(f.needD2){
    vector<vector<double> > xy = {xyz[0], xyz[1]};
    dists2d = treels::pointDistances(xy);
  }
  vector<double>& zv = w.zv;
  double n_pts = xyz[0].size();
  vector<double>& m = w.m;
  std::fill(m.begin(), m.end(), 0.0);
  m[0] = n_pts;
  if(f.needD3){
    m[1] = *min_element(dists3d.begin(), dists3d.end());
    m[2] = *max_element(dists3d.begin(), dists3d.end());
    m[3] = accumulate(dists3d.begin(), dists3d.end(), 0.0) / dists3d.size();
    m[4] = sqrt(treels::variance(dists3d));
    m[13] = *max_element(dists3d.begin(), dists3d.end()) / 2;
    m[14] = n_pts / ((4.0/3.0) * M_PI * pow(m[13], 3.0));
  }
  if(f.need3d){
    double sumprod = 0;
    for(auto& ev : eVal3d) sumprod += ev * log(ev);
    m[5] = (eVal3d[0] - eVal3d[1]) / eVal3d[0];
    m[6] = (eVal3d[1] - eVal3d[2]) / eVal3d[0];
    m[7] = eVal3d[2] / eVal3d[0];
    m[8] = pow((eVal3d[0] * eVal3d[1] * eVal3d[2]), (1.0/3.0));
    m[9] = (eVal3d[0] - eVal3d[2]) / eVal3d[0];
    m[10] = -sumprod;
    m[11] = eVal3d[0] + eVal3d[1] + eVal3d[2];
    m[12] = eVal3d[2] / m[11];
    for(int r = 0; r < 3; ++r) w.normal[r] = eVec3d[6 + r];
    m[15] = treels::vecAngle(zv, w.normal);
    for(int k = 0; k < 3; ++k) m[22 + k] = eVal3d[k];
    for(int k = 0; k < 9; ++k) m[25 + k] = eVec3d[k];
  }
  if(f.w[16] || f.w[17]){
    double zmax = *max_element(xyz[2].begin(), xyz[2].end());
    double zmin = *min_element(xyz[2].begin(), xyz[2].end());
    m[16] = zmax - zmin;
    double zmean = accumulate(xyz[2].begin(), xyz[2].end(), 0.0) / xyz[2].size();
    double zsumsq = 0;
    for(auto& pt : xyz[2]) zsumsq += pow(pt - zmean, 2);
    m[17] = sqrt(zsumsq / xyz[2].size());
  }
  if(f.needD2){
    m[18] = *max_element(dists2d.begin(), dists2d.end()) / 2;
    m[19] = n_pts / (M_PI * pow(m[18], 2.0));
  }
  if(f.need2d){
    m[20] = eVal2d[0] + eVal2d[1];
    m[21] = eVal2d[1] / eVal2d[0];
  }
  int k = 0;
  for(int i = 0; i < 34; ++i){
    if(!f.w[i]) continue;
    double v = m[i];
    cols[k++][row] = std::isfinite(v) ? v : 0;
  }
}

// From a given neighbour table: idx holds 1-based indices, as nabor returns them, for rows offset .. offset + nrow(idx) - 1
// [[Rcpp::export(.tls_point_metrics_fill)]]
void tls_point_metrics_fill(NumericVector X, NumericVector Y, NumericVector Z, IntegerMatrix idx, int offset, LogicalVector which,
                            List out, int threads = 1){
  MetricFlags f(Rcpp::as< vector<bool> >(which));
  const double* x = X.begin(); const double* y = Y.begin(); const double* z = Z.begin();
  const int* id = idx.begin();
  int nrow = idx.nrow(), ncol = idx.ncol();
  vector<double*> cols;
  for(int j = 0; j < out.size(); ++j) cols.push_back(REAL(out[j]));
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 512) num_threads(threads)
  #endif
  for(int r = 0; r < nrow; ++r){
    vector<vector<double> > xyz(3);
    MetricScratch w;
    for(int j = 0; j < ncol; ++j){
      int cell = id[r + (size_t)j * nrow];
      if(cell-- == 0) break;
      xyz[0].push_back(x[cell]); xyz[1].push_back(y[cell]); xyz[2].push_back(z[cell]);
    }
    metrics_row(xyz, f, cols, (size_t)offset + r, w);
  }
}

// Neighbour search and metrics together. The search is libnabo KDTREE_LINEAR_HEAP with sorted results and self matches allowed,
// which is what nabor::knn(xyz, k = k + 1) uses when k + 1 < 30, so the neighbours are the same; each thread queries its own block.
// [[Rcpp::export(.tls_point_metrics_knn)]]
void tls_point_metrics_knn(NumericVector X, NumericVector Y, NumericVector Z, int k, LogicalVector which, List out, int threads = 1,
                           int block = 4096){
  if(k >= 30) Rcpp::stop("k + 1 must be below 30 to match nabor's search");
  MetricFlags f(Rcpp::as< vector<bool> >(which));
  const Eigen::Index n = X.size();
  Eigen::MatrixXd cloud(3, n);
  for(Eigen::Index i = 0; i < n; ++i){ cloud(0, i) = X[i]; cloud(1, i) = Y[i]; cloud(2, i) = Z[i]; }
  Nabo::NNSearchD* tree = Nabo::NNSearchD::create(cloud, 3, Nabo::NNSearchD::KDTREE_LINEAR_HEAP);
  vector<double*> cols;
  for(int j = 0; j < out.size(); ++j) cols.push_back(REAL(out[j]));
  const double* x = X.begin(); const double* y = Y.begin(); const double* z = Z.begin();
  Eigen::Index nblocks = (n + block - 1) / block;
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
  #endif
  for(Eigen::Index b = 0; b < nblocks; ++b){
    Eigen::Index start = b * block, len = std::min<Eigen::Index>(block, n - start);
    Eigen::MatrixXd q = cloud.middleCols(start, len);
    Eigen::MatrixXi indices(k, len);
    Eigen::MatrixXd dists2(k, len);
    tree->knn(q, indices, dists2, k, 0, Nabo::NNSearchD::SORT_RESULTS | Nabo::NNSearchD::ALLOW_SELF_MATCH,
              std::numeric_limits<double>::infinity());
    vector<vector<double> > xyz(3);
    MetricScratch w;
    for(Eigen::Index r = 0; r < len; ++r){
      for(auto& v : xyz) v.clear();
      for(int j = 0; j < k; ++j){
        int cell = indices(j, r) + 1;  // the 1-based index nabor would return
        if(cell-- == 0) break;
        xyz[0].push_back(x[cell]); xyz[1].push_back(y[cell]); xyz[2].push_back(z[cell]);
      }
      metrics_row(xyz, f, cols, start + r, w);
    }
  }
  delete tree;
}

// Nearest reference point of each query point, as nabor::knn(ref, query, k = 1): the same libnabo search (KDTREE_LINEAR_HEAP, which
// nabor uses for k below 30), with each thread querying its own block. Returns the 1-based index and the distance.
// [[Rcpp::export(.tls_nearest)]]
List tls_nearest(NumericVector RX, NumericVector RY, NumericVector RZ, NumericVector QX, NumericVector QY, NumericVector QZ,
                 int threads = 1, int block = 8192){
  const Eigen::Index nr = RX.size(), nq = QX.size();
  IntegerVector idx(nq);
  NumericVector dist(nq);
  if(nr == 0){
    std::fill(idx.begin(), idx.end(), NA_INTEGER);
    std::fill(dist.begin(), dist.end(), R_PosInf);
    return List::create(Named("idx") = idx, Named("dist") = dist);
  }
  Eigen::MatrixXd cloud(3, nr);
  for(Eigen::Index i = 0; i < nr; ++i){ cloud(0, i) = RX[i]; cloud(1, i) = RY[i]; cloud(2, i) = RZ[i]; }
  Nabo::NNSearchD* tree = Nabo::NNSearchD::create(cloud, 3, Nabo::NNSearchD::KDTREE_LINEAR_HEAP);
  int* pidx = idx.begin();
  double* pdist = dist.begin();
  const double* qx = QX.begin(); const double* qy = QY.begin(); const double* qz = QZ.begin();
  Eigen::Index nblocks = (nq + block - 1) / block;
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
  #endif
  for(Eigen::Index b = 0; b < nblocks; ++b){
    Eigen::Index start = b * block, len = std::min<Eigen::Index>(block, nq - start);
    Eigen::MatrixXd q(3, len);
    for(Eigen::Index r = 0; r < len; ++r){ q(0, r) = qx[start + r]; q(1, r) = qy[start + r]; q(2, r) = qz[start + r]; }
    Eigen::MatrixXi indices(1, len);
    Eigen::MatrixXd dists2(1, len);
    tree->knn(q, indices, dists2, 1, 0, Nabo::NNSearchD::SORT_RESULTS | Nabo::NNSearchD::ALLOW_SELF_MATCH,
              std::numeric_limits<double>::infinity());
    for(Eigen::Index r = 0; r < len; ++r){
      pidx[start + r] = indices(0, r) + 1;
      pdist[start + r] = std::sqrt(dists2(0, r));
    }
  }
  delete tree;
  return List::create(Named("idx") = idx, Named("dist") = dist);
}

// Voxel thinning as TreeLS voxelFilter, reading the coordinate columns directly instead of copying them
// [[Rcpp::export(.tls_thin_xyz)]]
LogicalVector tls_thin_xyz(NumericVector X, NumericVector Y, NumericVector Z, double voxel_spacing){
  R_xlen_t n = X.size();
  LogicalVector keep(n);
  if(n == 0) return keep;
  const double xoffset = X[0], yoffset = Y[0], zoffset = Z[0];
  treels::VoxelSet ledger;
  ledger.reserve(n / 4);
  for(R_xlen_t i = 0; i < n; ++i){
    int nx = floor( (X[i] - xoffset) / voxel_spacing);
    int ny = floor( (Y[i] - yoffset) / voxel_spacing);
    int nz = floor( (Z[i] - zoffset) / voxel_spacing);
    array<int,3> voxel = {nx, ny, nz};
    keep[i] = ledger.insert(voxel).second;
  }
  return keep;
}

// Noise filter test: keep a point when its n nearest other points are all closer than its threshold. Uses the same libnabo
// search as nabor::knn(xyz, k = n + 1), whose first column (the point itself) the filters drop, so the distances are the same.
// threshold has length 1 (one value for all points) or one value per point.
// [[Rcpp::export(.nn_within_keep)]]
LogicalVector nn_within_keep(NumericVector X, NumericVector Y, NumericVector Z, int n, NumericVector threshold, int threads = 1,
                             int block = 8192){
  const Eigen::Index np = X.size();
  LogicalVector keep(np);
  if(np == 0) return keep;
  if(n + 1 >= 30) Rcpp::stop("n + 1 must be below 30 to match nabor's search");
  Eigen::MatrixXd cloud(3, np);
  for(Eigen::Index i = 0; i < np; ++i){ cloud(0, i) = X[i]; cloud(1, i) = Y[i]; cloud(2, i) = Z[i]; }
  Nabo::NNSearchD* tree = Nabo::NNSearchD::create(cloud, 3, Nabo::NNSearchD::KDTREE_LINEAR_HEAP);
  const double* thr = threshold.begin();
  bool one = threshold.size() == 1;
  int* out = LOGICAL(keep);
  const int k = n + 1;
  Eigen::Index nblocks = (np + block - 1) / block;
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
  #endif
  for(Eigen::Index b = 0; b < nblocks; ++b){
    Eigen::Index start = b * block, len = std::min<Eigen::Index>(block, np - start);
    Eigen::MatrixXd q = cloud.middleCols(start, len);
    Eigen::MatrixXi indices(k, len);
    Eigen::MatrixXd dists2(k, len);
    tree->knn(q, indices, dists2, k, 0, Nabo::NNSearchD::SORT_RESULTS | Nabo::NNSearchD::ALLOW_SELF_MATCH,
              std::numeric_limits<double>::infinity());
    for(Eigen::Index r = 0; r < len; ++r){
      double t = one ? thr[0] : thr[start + r];
      bool ok = true;
      for(int j = 1; j < k; ++j) if(!(std::sqrt(dists2(j, r)) < t)){ ok = false; break; }
      out[start + r] = ok;
    }
  }
  delete tree;
  return keep;
}
