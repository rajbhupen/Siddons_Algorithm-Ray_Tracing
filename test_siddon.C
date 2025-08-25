#include <TROOT.h>
#include <TH3D.h>
#include <TCanvas.h>
#include <TStyle.h>

#include <iostream>


#include "Siddons.h"

using namespace std;

int main() {


  gStyle->SetOptStat(0);
  
  // 1. Create a simple 3D histogram (10x10x10 voxels)
    TH3D* h3 = new TH3D("h3", "Test Grid", 10, 0, 10, 10, 0, 10, 10, 0, 10);

    // 2. Define a ray from x1 to x2
    double x1[3] = {0.0, 0.0, 0.0};
    double x2[3] = {10.0, 10.0, 10.0};

    // 3. Instantiate Siddons
    Siddons ray(x1, x2, h3);

    std::cout << "Voxels traversed by ray:\n";
    for (int ix = 1; ix <= h3->GetNbinsX(); ix++) {
        for (int iy = 1; iy <= h3->GetNbinsY(); iy++) {
            for (int iz = 1; iz <= h3->GetNbinsZ(); iz++) {
                double val = h3->GetBinContent(ix, iy, iz);
                if (val > 0.0) {
                    std::cout << "Voxel (" << ix << ", " << iy << ", " << iz
                              << ") -> segment length: " << val << "\n";
                }
            }
        }
    }

TCanvas* c1 = new TCanvas("c1", "Siddons 2D Views", 1200, 800);
c1->Divide(2,2);

// --- Pad 1: 3D histogram ---
// --- Draw 3D points ---
 c1->cd(1);
 h3->Project3D("xy")->Draw("colz:text");  // Draw points
 c1->cd(2);
 h3->Project3D("xz")->Draw("colz:text");  // Draw points
 c1->cd(3);
 h3->Project3D("yz")->Draw("colz:text");  // Draw points
 c1->cd(4);
 h3->Draw("lego");  // Draw points

 //gPad->Update();


c1->SaveAs("test_siddons.pdf");


    return 0;
}
