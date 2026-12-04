// Code to extract the Tracking Performances
// Shyam Kumar; INFN Bari, Italy
// shyam.kumar@ba.infn.it; shyam.kumar@cern.ch
// Pull distributions: https://indico.bnl.gov/event/28544/contributions/109057/attachments/62799/108633/ePIC_Tracking_Meeting_30June2025_ShyamKumar.pdf

#include "TGraphErrors.h"
#include "TF1.h"
#include "TRandom.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TMath.h"

#include <algorithm>
#include <sstream>
#include <podio/Reader.h>
#include <edm4hep/MCParticleCollection.h>
#include <edm4eic/TrackParametersCollection.h>

R__LOAD_LIBRARY(podioIO)
R__LOAD_LIBRARY(edm4hep)
R__LOAD_LIBRARY(edm4eic)

#define mpi 0.139  // 1.864 GeV/c^2

void Tracking_Performances(TString filename="tracking_output",TString particle="pi-", double mom=0.1, Double_t pTcut = 0.15, bool truth_seeding=false, TString output_dir=".")
{

  // style of the plot
   gStyle->SetPalette(1);
   gStyle->SetOptTitle(1);
   gStyle->SetTitleOffset(.85,"X");gStyle->SetTitleOffset(.85,"Y");
   gStyle->SetTitleSize(.05,"X");gStyle->SetTitleSize(.05,"Y");
   gStyle->SetLabelSize(.04,"X");gStyle->SetLabelSize(.04,"Y");
   gStyle->SetHistLineWidth(2);
   gStyle->SetOptFit(1);
   gStyle->SetOptStat(1);
   
   bool debug=true;	  
  // Tree with reconstructed tracks
   const int nbins_eta = 5;
   int theta_val[nbins_eta+1] ={3,50,45,135,130,177};
   int nfiles = 100; 
   double eta[nbins_eta+1]={-3.5,-2.5,-1.0,1.0,2.5,3.5};
   double pt[nbins_eta+1]={0.5,1.0,2.0,5.0,10.0,20.1};
   TH1D *histp[nbins_eta], *hpull_invp[nbins_eta], *hpull_d0xy[nbins_eta], *hpull_d0z[nbins_eta], *hpull_phi[nbins_eta], *hpull_theta[nbins_eta];  
   
    TH3D *h_d0xy_3d= new TH3D("h_d0xy_3d","Transverse Pointing Resolution",500,-0.1,0.1,70,-3.5,3.5,201,0.,20.1);
    TH3D *h_d0z_3d= new TH3D("h_d0z_3d","Longitudinal Pointing Resolution",500,-0.1,0.1,70,-3.5,3.5,201,0.,20.1);
   
   for (int i=0; i<nbins_eta; i++){
   histp[i] = new TH1D(Form("hist_etabin%d",i),Form("hist_etabin%d",i),600,-0.3,0.3);
   histp[i]->SetTitle(Form("%1.1f < #eta < %1.1f && p = %1.1f ",eta[i],eta[i+1],mom));
   histp[i]->SetName(Form("hist_mom_%1.1f_%1.1f_pmax_%1.1f",mom,eta[i],eta[i+1]));
   
   hpull_invp[i] = new TH1D(Form("hpull_invp_etabin%d",i),Form("hist_etabin%d",i),100,-10.0,10.0);
   hpull_invp[i]->SetTitle(Form("%1.1f < #eta < %1.1f && p = %1.1f (GeV/c);Pull (q/p);Entries (a.u.)",eta[i],eta[i+1],mom));
   hpull_invp[i]->SetName(Form("hpull_invp_%1.1f_%1.1f_pmax_%1.1f",mom,eta[i],eta[i+1]));
   
   hpull_d0xy[i] = new TH1D(Form("hpull_d0xy_etabin%d",i),Form("hist_etabin%d",i),100,-10.0,10.0);
   hpull_d0xy[i]->SetTitle(Form("%1.1f < #eta < %1.1f && p = %1.1f (GeV/c);Pull (d0_{xy});Entries (a.u.)",eta[i],eta[i+1],mom));
   hpull_d0xy[i]->SetName(Form("hpull_d0xy_%1.1f_%1.1f_pmax_%1.1f",mom,eta[i],eta[i+1]));
   
   hpull_d0z[i] = new TH1D(Form("hpull_d0z_etabin%d",i),Form("hist_etabin%d",i),100,-10.0,10.0);
   hpull_d0z[i]->SetTitle(Form("%1.1f < #eta < %1.1f && p = %1.1f (GeV/c);Pull (d0_{z});Entries (a.u.)",eta[i],eta[i+1],mom));
   hpull_d0z[i]->SetName(Form("hpull_d0z_%1.1f_%1.1f_pmax_%1.1f",mom,eta[i],eta[i+1]));
   
   hpull_phi[i] = new TH1D(Form("hpull_phi_etabin%d",i),Form("hist_etabin%d",i),100,-10.0,10.0);
   hpull_phi[i]->SetTitle(Form("%1.1f < #eta < %1.1f && p = %1.1f (GeV/c);Pull (#phi);Entries (a.u.)",eta[i],eta[i+1],mom));
   hpull_phi[i]->SetName(Form("hpull_phi_%1.1f_%1.1f_pmax_%1.1f",mom,eta[i],eta[i+1]));
   
   hpull_theta[i] = new TH1D(Form("hpull_theta_etabin%d",i),Form("hist_etabin%d",i),100,-10.0,10.0);
   hpull_theta[i]->SetTitle(Form("%1.1f < #eta < %1.1f && p = %1.1f (GeV/c);Pull (#theta);Entries (a.u.)",eta[i],eta[i+1],mom));
   hpull_theta[i]->SetName(Form("hpull_theta_%1.1f_%1.1f_pmax_%1.1f",mom,eta[i],eta[i+1]));
   }
   
   // Input file(s): TTree or RNTuple, whitespace-separated list and/or glob patterns
   std::vector<std::string> filenames;
   std::istringstream filename_stream(filename.Data());
   for (std::string f; filename_stream >> f;) filenames.push_back(f);
   auto reader = podio::makeReader(filenames);
   const auto nevents = reader.getEvents();
   if (debug) cout<<"Filename: "<<filename<<"\t NEvents: "<<nevents<<endl;
   if (nevents == 0) {printf("no events found !!!"); return;}

   const auto available = reader.readEvent(0).getAvailableCollections();
   auto has_collection = [&](const std::string& name) {
     return std::find(available.begin(), available.end(), name) != available.end();
   };
   if (!(has_collection("CentralCKFSeededTrackParameters") || has_collection("CentralCKFTruthSeededTrackParameters"))) {
     cerr << "Found neither CentralCKFSeededTrackParameters nor CentralCKFTruthSeededTrackParameters!" << endl;
     return;
   }
   bool is_old_style = has_collection("CentralCKFSeededTrackParameters");

   TString dir = "";
   TString dist_dir_mom = ""; TString dist_dir_dca = "";
   TString tag = "";
   if (truth_seeding) {
      dist_dir_mom = "mom_resol_truth"; dist_dir_dca = "dca_resol_truth"; dir = "truthseed";
      if (is_old_style) {
        tag = "";
      } else {
        tag = "TruthSeeded";
      }
   } else {
      dist_dir_mom = "mom_resol_realseed"; dist_dir_dca = "dca_resol_realseed"; dir = "realseed";
      if (is_old_style) {
        tag = "Seeded";
      } else {
        tag = "";
      }
   }

   const std::string track_parameters_name = Form("CentralCKF%sTrackParameters",tag.Data());
   // Collections to read (only these are unpacked from file)
   const std::vector<std::string> collections = {"MCParticles", track_parameters_name};

  int count =0;
  int matchId = 1; // Always matched track assigned the index 0 
  for (size_t ievent = 0; ievent < nevents; ++ievent)
  {
   const auto event = reader.readEvent(ievent, collections);
   const auto& mcparticles = event.get<edm4hep::MCParticleCollection>("MCParticles");
   const auto& tracks = event.get<edm4eic::TrackParametersCollection>(track_parameters_name);
   if (tracks.size()==0) continue;  // Events with no reco tracks skip them
   for (int i = 0; i < matchId; ++i){
   
     for (size_t j = 0; j < mcparticles.size(); ++j){
     	
      const auto mcp = mcparticles[j];
      if (mcp.getGeneratorStatus() !=1 && mcparticles.size()!=1) continue;
      // Track parameters are matched to MC particles by index (single-particle samples)
      if (j >= tracks.size()) continue;
      const auto track = tracks[j];
      TVector3 mom_MC(mcp.getMomentum().x,mcp.getMomentum().y,mcp.getMomentum().z); 
      Double_t theta_mc = mom_MC.Theta();   
      Double_t phi_mc = mom_MC.Phi();
      Double_t ptmc = mom_MC.Pt();
      Double_t etamc = mom_MC.Eta();
     
     if (fabs(ptmc) < pTcut) continue;
      Double_t pmc = mom_MC.Mag() / mcp.getCharge(); // 1./(q/p); similar to prec
      Double_t prec = 1./track.getQOverP(); 

      Double_t pzrec = prec*TMath::Cos(track.getTheta());  Double_t pt_rec = sqrt(prec*prec-pzrec*pzrec);  
      Double_t pzmc = mom_MC.Z();  
      
     // Double_t etamc = -1.0*TMath::Log(TMath::Tan((TMath::ACos(pzmc/fabs(pmc)))/2));
      Double_t p_resol = (prec-pmc)/pmc;
      // Accessing the pull distributions 
      const auto& cov = track.getCovariance().covariance; // access covariance
      const float d0xy = track.getLoc().a;
      const float d0z = track.getLoc().b;
      Double_t pull_invmom = (fabs(1./prec)-fabs(1./pmc))/sqrt(cov[14]); // cov[14] = sigma_1/p^2 
      Double_t pull_dcaxy = d0xy/sqrt(cov[0]); // cov[0] = sigma_l0^2 
      Double_t pull_dcaz = d0z/sqrt(cov[2]);  // cov[2] = sigma_l1^2 
      Double_t pull_phi = (track.getPhi()-phi_mc)/sqrt(cov[5]); // cov[5] = sigma_phi^2 
      Double_t pull_theta = (track.getTheta()-theta_mc)/sqrt(cov[9]); // cov[9] = sigma_theta^2          
      
      
      for (int ibin=0; ibin<nbins_eta; ++ibin){ 
      if(etamc>eta[ibin] && etamc<eta[ibin+1]){ 
      histp[ibin]->Fill(p_resol);
      hpull_invp[ibin]->Fill(pull_invmom);
      hpull_d0xy[ibin]->Fill(pull_dcaxy); 
      hpull_d0z[ibin]->Fill(pull_dcaz);
      hpull_phi[ibin]->Fill(pull_phi);
      hpull_theta[ibin]->Fill(pull_theta);  
      } 
      }
      h_d0xy_3d->Fill(d0xy*0.1, etamc, ptmc); // cm
      h_d0z_3d->Fill(d0z*0.1, etamc, ptmc); // cm
      } // Generated Tracks  
     } // Reco Tracks
       
   }// event loop ends    
  
   TFile *fout_mom = new TFile(Form("%s/%s/%s/mom/Performances_mom_%1.1f_%s_%s.root",output_dir.Data(),dir.Data(),particle.Data(),mom,dist_dir_mom.Data(),particle.Data()),"recreate");
   fout_mom->cd();
   for (int ibin=0; ibin<nbins_eta; ++ibin){
   histp[ibin]->Write();
   hpull_invp[ibin]->Write();
   hpull_d0xy[ibin]->Write(); 
   hpull_d0z[ibin]->Write();
   hpull_phi[ibin]->Write();
   hpull_theta[ibin]->Write();
   }
   fout_mom->Close();

   TFile *fout_dca = new TFile(Form("%s/%s/%s/dca/Performances_dca_%1.1f_%s_%s.root",output_dir.Data(),dir.Data(),particle.Data(),mom,dist_dir_dca.Data(),particle.Data()),"recreate");
   fout_dca->cd();
    h_d0xy_3d->Write();
    h_d0z_3d->Write();
    fout_dca->Close();
}
