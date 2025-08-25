#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include "TH3D.h"
#include <iostream>
class Siddons {
public:
  Siddons();
  Siddons(double x1[3], double x2[3], TH3D* imageGrid);
  ~Siddons();

  void CalculateAlphaRange();
  void CalculateIndicesRange();
  void merge();
  void calculateVoxelIndices();

private:
  TH3D* imageGrid;

  int Nx, Ny, Nz;
  double dx, dy, dz;
  double alphaMin, alphaMax;
  int iMin, iMax;
  int jMin, jMax;
  int kMin, kMax;

  double x1[3], x2[3];

  std::vector<double> alphaX;
  std::vector<double> alphaY;
  std::vector<double> alphaZ;

  std::vector<double> selalphaX;
  std::vector<double> selalphaY;
  std::vector<double> selalphaZ;

  std::vector<double> alphaAll;

  std::vector<int> voxelX;
  std::vector<int> voxelY;
  std::vector<int> voxelZ;
};
