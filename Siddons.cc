#include "Siddons.h"

using namespace std;
Siddons::Siddons() 
  : Nx(0), Ny(0), Nz(0), alphaMin(0.0), alphaMax(1.0) 
{}

Siddons::Siddons(double r1[3], double r2[3], TH3D* hist3D) {


  alphaX.clear();
  alphaY.clear();
  alphaZ.clear();

  selalphaX.clear();
  selalphaY.clear();
  selalphaZ.clear();

  alphaAll.clear();

  voxelX.clear();
  voxelY.clear();
  voxelZ.clear();

  for(int dim=0;dim<3;dim++){
    x1[dim] = r1[dim];
    x2[dim] = r2[dim];
  }
  
  imageGrid = hist3D;
  Nx = imageGrid->GetNbinsX();
  Ny = imageGrid->GetNbinsY();
  Nz = imageGrid->GetNbinsZ();

  dx = imageGrid->GetXaxis()->GetBinWidth(1);
  dy = imageGrid->GetYaxis()->GetBinWidth(1);
  dz = imageGrid->GetZaxis()->GetBinWidth(1);

  std::cout << "Nx = " << Nx << ", dx = " << dx << std::endl;
  std::cout << "Ny = " << Ny << ", dy = " << dy << std::endl;
  std::cout << "Nz = " << Nz << ", dz = " << dz << std::endl;
    
  // avoid perpendicular rays (parallel to axis)
  if (fabs(x2[0] - x1[0]) < 1e-9 &&
      fabs(x2[1] - x1[1]) < 1e-9 &&
      fabs(x2[2] - x1[2]) < 1e-9) return;

  alphaX.resize(Nx + 1);
  alphaY.resize(Ny + 1);
  alphaZ.resize(Nz + 1);

  // fill alphaX
  for (int ix = 0; ix <= Nx; ++ix) {
    double Xp = imageGrid->GetXaxis()->GetBinLowEdge(ix + 1);
    alphaX[ix] = (Xp - x1[0]) / (x2[0] - x1[0]);
  }

  // fill alphaY
  for (int iy = 0; iy <= Ny; ++iy) {
    double Yp = imageGrid->GetYaxis()->GetBinLowEdge(iy + 1);
    alphaY[iy] = (Yp - x1[1]) / (x2[1] - x1[1]);
  }

  // fill alphaZ
  for (int iz = 0; iz <= Nz; ++iz) {
    double Zp = imageGrid->GetZaxis()->GetBinLowEdge(iz + 1);
    alphaZ[iz] = (Zp - x1[2]) / (x2[2] - x1[2]);
  }

  CalculateAlphaRange();

  if (alphaMax <= alphaMin) return; //ray doesnt intersect CT array
  CalculateIndicesRange();
  merge();
  calculateVoxelIndices();
    
}

Siddons::~Siddons() {}

void Siddons::CalculateAlphaRange() {

  alphaMin = std::max({0.0,
      std::min(alphaX[0], alphaX[Nx]),
      std::min(alphaY[0], alphaY[Ny]),
      std::min(alphaZ[0], alphaZ[Nz])});

  alphaMax = std::min({1.0,
      std::max(alphaX[0], alphaX[Nx]),
      std::max(alphaY[0], alphaY[Ny]),
      std::max(alphaZ[0], alphaZ[Nz])});

  // If the first point lies inside the grid, start from alpha = 0
  if (x1[0] > imageGrid->GetXaxis()->GetBinLowEdge(1) &&
      x1[0] < imageGrid->GetXaxis()->GetBinLowEdge(Nx+1) &&
      x1[1] > imageGrid->GetYaxis()->GetBinLowEdge(1) &&
      x1[1] < imageGrid->GetYaxis()->GetBinLowEdge(Ny+1) &&
      x1[2] > imageGrid->GetZaxis()->GetBinLowEdge(1) &&
      x1[2] < imageGrid->GetZaxis()->GetBinLowEdge(Nz+1)) 
    {
      alphaMin = 0.0;
    }

  // If the second point lies inside the grid, end at alpha = 1
  if (x2[0] > imageGrid->GetXaxis()->GetBinLowEdge(1) &&
      x2[0] < imageGrid->GetXaxis()->GetBinLowEdge(Nx+1) &&
      x2[1] > imageGrid->GetYaxis()->GetBinLowEdge(1) &&
      x2[1] < imageGrid->GetYaxis()->GetBinLowEdge(Ny+1) &&
      x2[2] > imageGrid->GetZaxis()->GetBinLowEdge(1) &&
      x2[2] < imageGrid->GetZaxis()->GetBinLowEdge(Nz+1)) 
    {
      alphaMax = 1.0;
    }

  std::cout << "alphaMin: " << alphaMin << std::endl;
  std::cout << "alphaMax: " << alphaMax << std::endl;

}


void Siddons::CalculateIndicesRange() {
  std::cout << "void Siddons::CalculateIndicesRange() {" << std::endl;
  std::cout << "alphaMin: " << alphaMin << std::endl;
  std::cout << "alphaMax: " << alphaMax << std::endl;

  // --- X direction ---
  double dxRay = x2[0] - x1[0];

  std::cout << " dxRay: "<< dxRay << std::endl;

  if (dxRay >= 0.0) {
    iMin = static_cast<int>(std::floor((x1[0] + alphaMin * dxRay -
					imageGrid->GetXaxis()->GetBinLowEdge(1)) / dx)) + 1;

    iMax = static_cast<int>(std::floor((x1[0] + alphaMax * dxRay -
					imageGrid->GetXaxis()->GetBinLowEdge(1)) / dx));

    
  } else {
    iMin = static_cast<int>(std::floor((x1[0] + alphaMax * dxRay -
					imageGrid->GetXaxis()->GetBinLowEdge(1)) / dx)) + 1;

    iMax = static_cast<int>(std::floor((x1[0] + alphaMin * dxRay -
					imageGrid->GetXaxis()->GetBinLowEdge(1)) / dx));


  }

  std::cout << " iMin: "<<iMin <<" iMax: "<< iMax << std::endl;

  selalphaX.resize(iMax - iMin + 1);

  if (dxRay >= 0.0) {
    int idx = 0;
    for (int ix = iMin; ix <= iMax; ++ix) {
      double Xp = imageGrid->GetXaxis()->GetBinLowEdge(ix + 1);
      selalphaX[idx] = (Xp - x1[0]) / dxRay;
      idx++;
    }      
  }
  else if (dxRay < 0.0) {
    int idx = 0;
    for (int ix = iMax; ix >= iMin; --ix) {
      double Xp = imageGrid->GetXaxis()->GetBinLowEdge(ix + 1);
      selalphaX[idx] = (Xp - x1[0]) / dxRay;
    }

  }

  // --- Y direction ---
  double dyRay = x2[1] - x1[1];

  if (dyRay >= 0.0) {
    jMin = static_cast<int>(std::floor((x1[1] + alphaMin * dyRay -
					imageGrid->GetYaxis()->GetBinLowEdge(1)) / dy)) + 1;
    jMax = static_cast<int>(std::floor((x1[1] + alphaMax * dyRay -
					imageGrid->GetYaxis()->GetBinLowEdge(1)) / dy));
  } else {
    jMin = static_cast<int>(std::floor((x1[1] + alphaMax * dyRay -
					imageGrid->GetYaxis()->GetBinLowEdge(1)) / dy)) + 1;
    jMax = static_cast<int>(std::floor((x1[1] + alphaMin * dyRay -
					imageGrid->GetYaxis()->GetBinLowEdge(1)) / dy));
  }

  std::cout << " jMin: "<<jMin <<" jMax: "<< jMax << std::endl;

  selalphaY.resize(jMax - jMin + 1);
  if (dyRay >= 0.0) {
    int idx = 0;
    for (int iy = jMin; iy <= jMax; ++iy) {
      double Yp = imageGrid->GetYaxis()->GetBinLowEdge(iy + 1);
      selalphaY[idx++] = (Yp - x1[1]) / dyRay;
    }
  } else {
    int idx = 0;
    for (int iy = jMax; iy >= jMin; --iy) {
      double Yp = imageGrid->GetYaxis()->GetBinLowEdge(iy + 1);
      selalphaY[idx++] = (Yp - x1[1]) / dyRay;
    }
  }

  // --- Z direction ---
  double dzRay = x2[2] - x1[2];

  if (dzRay >= 0.0) {
    kMin = static_cast<int>(std::floor((x1[2] + alphaMin * dzRay -
					imageGrid->GetZaxis()->GetBinLowEdge(1)) / dz)) + 1;
    kMax = static_cast<int>(std::floor((x1[2] + alphaMax * dzRay -
					imageGrid->GetZaxis()->GetBinLowEdge(1)) / dz));
  } else {
    kMin = static_cast<int>(std::floor((x1[2] + alphaMax * dzRay -
					imageGrid->GetZaxis()->GetBinLowEdge(1)) / dz)) + 1;
    kMax = static_cast<int>(std::floor((x1[2] + alphaMin * dzRay -
					imageGrid->GetZaxis()->GetBinLowEdge(1)) / dz));
  }


  std::cout << " kMin: "<<kMin <<" kMax: "<< kMax << std::endl;

  selalphaZ.resize(kMax - kMin + 1);
  if (dzRay >= 0.0) {
    int idx = 0;
    for (int iz = kMin; iz <= kMax; ++iz) {
      double Zp = imageGrid->GetZaxis()->GetBinLowEdge(iz + 1);
      selalphaZ[idx++] = (Zp - x1[2]) / dzRay;
    }
  } else {
    int idx = 0;
    for (int iz = kMax; iz >= kMin; --iz) {
      double Zp = imageGrid->GetZaxis()->GetBinLowEdge(iz + 1);
      selalphaZ[idx++] = (Zp - x1[2]) / dzRay;
    }
  }


  std::cout << "void Siddons::CalculateIndicesRange() }" << std::endl;

}
  


void Siddons::merge() {
  std::cout << "void Siddons::merge() {" << std::endl;

  size_t ix = 0, iy = 0, iz = 0;
  alphaAll.clear();
  alphaAll.reserve(selalphaX.size() + selalphaY.size() + selalphaZ.size());

  alphaAll.push_back(alphaMin);
  const double eps = 1e-9; // tolerance for floating point comparison

  while (ix < selalphaX.size() || iy < selalphaY.size() || iz < selalphaZ.size()) {
    double valX = (ix < selalphaX.size()) ? selalphaX[ix] : 1e20;
    double valY = (iy < selalphaY.size()) ? selalphaY[iy] : 1e20;
    double valZ = (iz < selalphaZ.size()) ? selalphaZ[iz] : 1e20;

    // Find minimum among valX, valY, valZ
    double val = std::min({valX, valY, valZ});

    // Only push if alphaAll is empty or value differs from last pushed
    if (alphaAll.empty() || std::fabs(alphaAll.back() - val) > eps) {
      alphaAll.push_back(val);
    }

    // Advance whichever matched the minimum (within tolerance)
    if (std::fabs(val - valX) < eps) ix++;
    if (std::fabs(val - valY) < eps) iy++;
    if (std::fabs(val - valZ) < eps) iz++;
  }
  alphaAll.push_back(alphaMax);


  std::cout << "void Siddons::merge() }" << std::endl;
}
    
    
void Siddons::calculateVoxelIndices() {
  std::cout << "void Siddons::calculateVoxelIndices() {" << std::endl;

  //two adjacent terms in alphaAll represents intersections of the ray with a particular voxel. The voxel i,j,k which corresponds to intersection m and m-1 is that which contains the midpoint of the two intersections.
  
  int nVoxels = alphaAll.size() - 1;
  voxelX.resize(nVoxels);
  voxelY.resize(nVoxels);
  voxelZ.resize(nVoxels);

  int id = 0;
  for (int ij = 1; ij < alphaAll.size(); ij++) {
    double alphaMid = 0.5 * (alphaAll[ij] + alphaAll[ij - 1]);

    voxelX[id] = static_cast<int>(1 + (x1[0] + alphaMid * (x2[0] - x1[0]) 
				       - imageGrid->GetXaxis()->GetBinLowEdge(1)) / dx);
    voxelY[id] = static_cast<int>(1 + (x1[1] + alphaMid * (x2[1] - x1[1]) 
				       - imageGrid->GetYaxis()->GetBinLowEdge(1)) / dy);
    voxelZ[id] = static_cast<int>(1 + (x1[2] + alphaMid * (x2[2] - x1[2]) 
				       - imageGrid->GetZaxis()->GetBinLowEdge(1)) / dz);

    //raj store segment length rather than just filling that voxel/bin
    double rayLength = sqrt(
			    (x2[0]-x1[0])*(x2[0]-x1[0]) +
			    (x2[1]-x1[1])*(x2[1]-x1[1]) +
			    (x2[2]-x1[2])*(x2[2]-x1[2])
			    );

    double segmentLength = (alphaAll[ij] - alphaAll[ij-1]) * rayLength;

    double prevContent = imageGrid->GetBinContent(voxelX[id], voxelY[id], voxelZ[id]);
    imageGrid->SetBinContent(voxelX[id], voxelY[id], voxelZ[id], prevContent + segmentLength);

    id++;
  }
  std::cout << "void Siddons::calculateVoxelIndices() }" << std::endl;

}
