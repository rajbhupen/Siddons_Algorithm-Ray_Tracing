#include<iostream>
#include <TROOT.h>
#include <TH3D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TRandom.h>
#include <TStyle.h>
#include <TMath.h>
#include <TVector3.h>
#include "TFile.h"
#include "TPostScript.h"


#include "Siddons.h"
#define TYPE3

int main() {

  gStyle->SetPalette(kDarkBodyRadiator);
  gStyle->SetOptLogz(0);
  

  // Geometry
  double gantryRadius = 500.0; // mm
  double gantryHeight = 750.0; // mm halflength
  int nentries = 100000;

  // Image grid
  int nbinsX = 100, nbinsY = 100, nbinsZ = 100;
  double xmin = -10.0, xmax = 10.0;
  double ymin = -10.0, ymax = 10.0;
  double zmin = -10.0, zmax = 10.0;

  TFile* fileOut = new TFile("standalonePET.root","RECREATE");

  // Histograms
  TH3D* InputHitMapXYZ = new TH3D("InputHitMapXYZ", "Photon Hits on Detector",
				  500, -gantryRadius, gantryRadius,
				  500, -gantryRadius, gantryRadius,
				  500, -gantryRadius, gantryRadius);

  TH3D* LORImageGridXYZ = new TH3D("LORImageGridXYZ", "LOR Path Hits",
				   nbinsX, xmin, xmax,
				   nbinsY, ymin, ymax,
				   nbinsZ, zmin, zmax);
  
  TH3D* MidPointImageGridXYZ = new TH3D("MidPointImageGridXYZ", "Midpoints of LORs",
					nbinsX, xmin, xmax,
					nbinsY, ymin, ymax,
					nbinsZ, zmin, zmax);

  TH3D* SourceVertexXYZ = new TH3D("SourceVertexXYZ", "Annihilation Source Vertex (XYZ)",
				   nbinsX, xmin, xmax,
				   nbinsY, ymin, ymax,
				   nbinsZ, zmin, zmax);
  
    TH3D* SiddonsImageGridXYZ = new TH3D("SiddonsImageGridXYZ", "Siddons Method",
				   nbinsX, xmin, xmax,
				   nbinsY, ymin, ymax,
				   nbinsZ, zmin, zmax);

  for (int ij = 0; ij < nentries; ij++) {
    double vertex[3] = {0.0};

#ifdef TYPE3
    double centers[4][3] = {
      {-5, -5, 0}, {-5,  5, 0},
      { 5, -5, 0}, { 5,  5, 0}
    };
    int myindex = int(gRandom->Uniform() * 4);

    double radPos = 3 * gRandom->Uniform();  // 0–3 mm radial spread
    double thetaPos = acos(1 - 2 * gRandom->Uniform());
    double phiPos   = 2 * TMath::Pi() * gRandom->Uniform();

    double jitter[3] = {
      radPos * cos(phiPos) * sin(thetaPos),
      radPos * sin(phiPos) * sin(thetaPos),
      radPos * cos(thetaPos)
    };

    vertex[0] = centers[myindex][0] + jitter[0];
    vertex[1] = centers[myindex][1] + jitter[1];
    vertex[2] = centers[myindex][2] + jitter[2];
#endif

#ifdef TYPE2
    vertex[0] = 10.0;
    vertex[1] = 10.0;
    vertex[2] = 10.0;
#endif

    SourceVertexXYZ->Fill(vertex[0], vertex[1], vertex[2]);

    // Emit in random direction
    double theta = acos(1 - 2 * gRandom->Uniform());
    double phi   = 2 * TMath::Pi() * gRandom->Uniform();

    double dx = sin(theta) * cos(phi);
    double dy = sin(theta) * sin(phi);
    double dz = cos(theta);

    // Intersection with cylinder: x^2 + y^2 = R^2
    // x = vertex[0] + t * dx
    // y = vertex[1] + t * dy

    double A = dx*dx + dy*dy;
    double B = 2 * (vertex[0]*dx + vertex[1]*dy);
    double C = vertex[0]*vertex[0] + vertex[1]*vertex[1] - gantryRadius*gantryRadius;

    double D = B*B - 4*A*C;
    if (D < 0) continue;  // no real solution

    double t1 = (-B + sqrt(D)) / (2*A);
    double t2 = (-B - sqrt(D)) / (2*A);

    // Get both hit positions
    TVector3 hit1(vertex[0] + t1*dx, vertex[1] + t1*dy, vertex[2] + t1*dz);
    TVector3 hit2(vertex[0] + t2*dx, vertex[1] + t2*dy, vertex[2] + t2*dz);

    // Reject if z is out of gantry bounds
    if (fabs(hit1.Z()) > gantryHeight/2 || fabs(hit2.Z()) > gantryHeight/2)
      continue;

    // Fill detector hit map
    InputHitMapXYZ->Fill(hit1.X(), hit1.Y(), hit1.Z());
    InputHitMapXYZ->Fill(hit2.X(), hit2.Y(), hit2.Z());
    
    // Check back-to-back
    double dphi = fabs(atan2(hit1.Y(), hit1.X()) - atan2(hit2.Y(), hit2.X())) * 180.0 / TMath::Pi();
    if (dphi > 180.0) dphi = 360.0 - dphi;

    if (dphi >= 170.0) {
      // Midpoint of LOR
      TVector3 midpoint = 0.5 * (hit1 + hit2);
      MidPointImageGridXYZ->Fill(midpoint.X(), midpoint.Y(), midpoint.Z());

      // Fill line (LOR) between hits

      // We want a point P(t) that lies along the line from point A to point B.
      // Define the direction vector D = B - A = (x2 - x1, y2 - y1, z2 - z1)
	
      // A point along the line in the direction from A to B is given by:
      //     P(t) = A + t * D
      // Substituting D = B - A gives:
      //     P(t) = A + t * (B - A)
	
      //     P(t) = A + t*B - t*A
      //     P(t) = (1 - t)*A + t*B

      int steps = 1000;
      for (int s = 0; s <= steps; ++s) {
        double t = s / static_cast<double>(steps);
        double x = (1 - t) * hit1.X() + t * hit2.X();
        double y = (1 - t) * hit1.Y() + t * hit2.Y();
	double z = (1 - t) * hit1.Z() + t * hit2.Z();

        LORImageGridXYZ->Fill(x, y, z);
      }

      //Siddon Method:
      double start[3] = { hit1.X(), hit1.Y(), hit1.Z() };
      double end[3]   = { hit2.X(), hit2.Y(), hit2.Z() };
      
      Siddons ray(start, end, SiddonsImageGridXYZ);
    }
  }

  std::cout << "Entries in InputHitMapXYZ: " << InputHitMapXYZ->GetEntries() << std::endl;
  std::cout << "Entries in LORImageGridXYZ: " << LORImageGridXYZ->GetEntries() << std::endl;
  std::cout << "Entries in MidPointImageGridXYZ: " << MidPointImageGridXYZ->GetEntries() << std::endl;



  //Plotting
  gStyle->SetOptStat(0);

  TPostScript ps("standalonePET.ps");
  TCanvas* c1 = new TCanvas("c1", "Standalone PET Simulation", 900, 1200);
  c1->Divide(2, 3, 1e-5,1e-5);
  ps.NewPage();
  

  c1->cd(1); SourceVertexXYZ->Draw("");
  c1->cd(2); InputHitMapXYZ->Draw("");
  c1->cd(3); MidPointImageGridXYZ->Draw("");
  c1->cd(4); LORImageGridXYZ->Draw("");
  c1->cd(5); SiddonsImageGridXYZ->Draw("");
  
  c1->Update();
  ps.NewPage();

  c1->Clear();
  c1->Divide(2, 3, 1e-5,1e-5);

  //Save XY Projection
  c1->cd(1); SourceVertexXYZ->Project3D("XY")->Draw("colz");
  c1->cd(2); InputHitMapXYZ->Project3D("XY")->Draw("colz");
  c1->cd(3); MidPointImageGridXYZ->Project3D("XY")->Draw("colz");
  c1->cd(4); LORImageGridXYZ->Project3D("XY")->Draw("colz");
  c1->cd(5); SiddonsImageGridXYZ->Project3D("XY")->Draw("colz");
  
  c1->Update();
  ps.NewPage();

  c1->Clear();
  c1->Divide(2, 3, 1e-5,1e-5);

  //Save XZ Projection
  c1->cd(1); SourceVertexXYZ->Project3D("XZ")->Draw("colz");
  c1->cd(2); InputHitMapXYZ->Project3D("XZ")->Draw("colz");
  c1->cd(3); MidPointImageGridXYZ->Project3D("XZ")->Draw("colz");
  c1->cd(4); LORImageGridXYZ->Project3D("XZ")->Draw("colz");
  c1->cd(5); SiddonsImageGridXYZ->Project3D("XZ")->Draw("colz");
  
  c1->Update();
  ps.NewPage();

  c1->Clear();
  c1->Divide(2, 3, 1e-5,1e-5);

    //Save XZ Projection
  c1->cd(1); SourceVertexXYZ->Project3D("YZ")->Draw("colz");
  c1->cd(2); InputHitMapXYZ->Project3D("YZ")->Draw("colz");
  c1->cd(3); MidPointImageGridXYZ->Project3D("YZ")->Draw("colz");
  c1->cd(4); LORImageGridXYZ->Project3D("YZ")->Draw("colz");
  c1->cd(5); SiddonsImageGridXYZ->Project3D("YZ")->Draw("colz");
  
  c1->Update();
  ps.NewPage();


  //Write to rootfile
  fileOut->cd();
  SourceVertexXYZ->Write();
  InputHitMapXYZ->Write();
  LORImageGridXYZ->Write();
  SiddonsImageGridXYZ->Write();
  MidPointImageGridXYZ->Write();

  fileOut->Close();
  
  
  return 0;
}
