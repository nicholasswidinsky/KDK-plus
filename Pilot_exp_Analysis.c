#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <filesystem>
#include "TCanvas.h"
#include "TProfile.h"
#include "TH2D.h"
#include "TFile.h"
#include "TF1.h"
#include "TTree.h"
#include "TTreeReader.h"
#include <ROOT/RDataFrame.hxx>
#include "TVirtualPad.h"


void CanvasPadding (TVirtualPad *pad, float L, float R, float T, float B) {
    pad->SetLeftMargin(L);
    pad->SetRightMargin(R);
    pad->SetTopMargin(T);
    pad->SetBottomMargin(B);
}

void Pilot_exp_Analysis () {

    TFile *file = TFile::Open("/home/nick/PhD/KDK+/Pilot_exp/Pilot_exp_total_Data/Pilot_exp_total_data.root");

    std::vector<std::vector<int>> CoincChannels =   {{0,1,2}, // Define the coincidence channel pairs. 
                                                    //  {0,1,3}, 
                                                    //  {0,1,4},
                                                    //  {0,1,5},
                                                    //  {0,1,2,3},
                                                    //  {0,1,4,5},
                                                    };


    

    if (!file || file->IsZombie()) {
        std::cerr << "Could not open file\n"; return;
    }
    file->ls();


    std::vector<ROOT::RDF::RResultsPtr<TH1D>> Hist1D;
    
    for (int ch = 0; ch < CoincChannels.size();ch++) {
        
        std::string treeName = "coinc_ch";
        for (int j = 0; j < CoincChannels[ch].size();j++) {
            treeName = treeName + "_" + std::to_string(CoincChannels[ch][j]);
        }

        TTree *tree = (TTree*)file->Get(treeName.c_str());
        tree->Print();

        // ROOT::RDataFrame df(treeName, file);
        ROOT::RDataFrame df(*tree);

        for (int j = 0; j < CoincChannels[ch].size();j++) {
            std::string tag = "Histogram_" + std::to_string(CoincChannels[ch][j]);
            std::string branchName = "Energy_" + std::to_string(CoincChannels[ch][j]);

            ROOT:RDF::TH1DModel model(tag.c_str(),
                                    "Energy Hist;Integral (ADC); Counts/bin",
                                    100,0.,4100);       
            Hist1D.push_back(df.Histo1D(moddel,branchName))
            // Hist1D.push_back(df.Histo1D({tag.c_str(),"Energy Hist;Integral (ADC); Counts/bin",100,0,4100}, branchName));
        }

        TCanvas *c = new TCanvas("c", "Energy Hist", 800,600);
        c->Divide(2,2);

        for (int i = 0; i < Hist1D.size();i++) {
            auto pad = c->cd(i+1);
            CanvasPadding(pad,0.15,0.20,0.10,0.15);

            Hist1D[i]->DrawClone();
            
        }
        c->Update();

        // TTreeReader reader(treeName,file);
    }
}
