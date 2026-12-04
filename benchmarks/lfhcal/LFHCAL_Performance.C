// Code to extract the Tracking Performances
// Shyam Kumar; INFN Bari, Italy
// shyam.kumar@ba.infn.it; shyam.kumar@cern.ch

#include "TGraphErrors.h"
#include "TF1.h"
#include "TRandom.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TMath.h"
#include "TVector3.h"

#include <sstream>
#include <podio/Reader.h>
#include <edm4hep/MCParticleCollection.h>
#include <edm4eic/ClusterCollection.h>

R__LOAD_LIBRARY(podioIO)
R__LOAD_LIBRARY(edm4hep)
R__LOAD_LIBRARY(edm4eic)

#define mpi 0.139  // 1.864 GeV/c^2

void LFHCAL_Performance(TString filename="tracking_output",TString particle="pi-", double mom=0.1, Double_t pTcut = 0.0, TString name = "", TString output_dir=".")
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
   
   TString dir = "";
   TString dist_dir_mom = "mom_resol";
      
   bool debug=true;	  
  // Tree with reconstructed tracks
   const int nbins_eta = 5;
   int nfiles = 100; 
   double eta[nbins_eta+1]={1.2,1.5,2,2.5,3,3.5};
   double pt[nbins_eta+1]={0.5,1.0,2.0,5.0,10.0,20.1};
   TH1D *histp[nbins_eta]; 
   
   
   for (int i=0; i<nbins_eta; i++){
   histp[i] = new TH1D(Form("hist_etabin%d",i),Form("hist_etabin%d",i),600,-1,1);
   histp[i]->SetTitle(Form("%1.1f < #eta < %1.1f && p = %1.1f ",eta[i],eta[i+1],mom));
   histp[i]->SetName(Form("hist_mom_%1.1f_%1.1f_pmax_%1.1f",mom,eta[i],eta[i+1]));
   }
   
   // Input file(s): TTree or RNTuple, whitespace-separated list and/or glob patterns
   std::vector<std::string> filenames;
   std::istringstream filename_stream(filename.Data());
   for (std::string f; filename_stream >> f;) filenames.push_back(f);
   auto reader = podio::makeReader(filenames);
   const auto nevents = reader.getEvents();
   if (debug) cout<<"Filename: "<<filename<<"\t NEvents: "<<nevents<<endl;

  // Collections to read (only these are unpacked from file)
  const std::vector<std::string> collections = {"MCParticles", "LFHCALClusters", "EcalEndcapPClusters"};

  int count =0;
  int matchId = 1; // Always matched track assigned the index 0 
  for (size_t ievent = 0; ievent < nevents; ++ievent)
    {
      std::cout << "events = " << count++ << std::endl;
      const auto event = reader.readEvent(ievent, collections);
      const auto& mcparticles = event.get<edm4hep::MCParticleCollection>("MCParticles");
      const auto& lfhcal_clusters = event.get<edm4eic::ClusterCollection>("LFHCALClusters");
      const auto& ecal_clusters = event.get<edm4eic::ClusterCollection>("EcalEndcapPClusters");
      for (const auto& mcp : mcparticles)
	{
	  if (mcp.getGeneratorStatus() !=1 && mcparticles.size()!=1) continue;
	  const auto& mom_mc = mcp.getMomentum();
	  Double_t pzmc = mom_mc.z;  
	  Double_t ptmc = sqrt(mom_mc.x*mom_mc.x+mom_mc.y*mom_mc.y); 
	  Double_t pmc = sqrt(mom_mc.x*mom_mc.x+mom_mc.y*mom_mc.y+mom_mc.z*mom_mc.z); // 1./(q/p); similar to prec
	  Double_t etamc = -1.0*TMath::Log(TMath::Tan((TMath::ACos(pzmc/fabs(pmc)))/2));
	  Double_t phimc = TMath::ATan2(mom_mc.y,mom_mc.x);
	  std::cout << "neutron p=" << pmc << " pt=" << ptmc << std::endl;
	  
	  if (fabs(ptmc) < pTcut) continue;

	  float l_px_tot=0;
	  float l_py_tot=0;
	  float l_pz_tot=0;
	  float l_e_tot=0;

	  std::cout << "LFHCAL nclus=" << lfhcal_clusters.size() << " ECAL nclus=" << ecal_clusters.size() << std::endl;
	  for (const auto& cluster : lfhcal_clusters)
	    {
	      float e = cluster.getEnergy();
	      const auto& pos = cluster.getPosition();
	      TVector3 v(pos.x,pos.y,pos.z);
	      v.Print();
	      float eta = v.PseudoRapidity();
	      float phi = v.Phi();
	      float pt = e/cosh(eta);
	      std::cout << "LFHCAL clus: e=" << e << " eta=" << eta << " pt=" << pt << std::endl;
	      l_e_tot += e;
	      l_px_tot += pt*cos(phi);
	      l_py_tot += pt*sin(phi);
	      l_pz_tot += pt*sinh(eta);
	    }
	  
	  float e_px_tot=0;
	  float e_py_tot=0;
	  float e_pz_tot=0;
	  float e_e_tot=0;

	  for (const auto& cluster : ecal_clusters)
	    {
	      float e = cluster.getEnergy();
	      const auto& pos = cluster.getPosition();
	      TVector3 v(pos.x,pos.y,pos.z);
	      float eta = v.PseudoRapidity();
	      float phi = v.Phi();
	      float pt = e/cosh(eta);
	      std::cout << "ECAL clus: e=" << e << " eta=" << eta << " pt=" << pt << std::endl;
	      e_e_tot += e;
	      e_px_tot += pt*cos(phi);
	      e_py_tot += pt*sin(phi);
	      e_pz_tot += pt*sinh(eta);
	    }

	  std::cout << "LFHCAL e=" <<l_e_tot << " ECAL e=" << e_e_tot << std::endl;
	  float px_tot = l_px_tot+e_px_tot;
	  float py_tot = l_py_tot+e_py_tot;
	  float pz_tot = l_pz_tot+e_pz_tot;
	  float e_tot = l_e_tot+e_e_tot;
	  
	  float prec = sqrt(px_tot*px_tot+py_tot*py_tot+pz_tot*pz_tot);
	  float ptrec = sqrt(px_tot*px_tot+py_tot*py_tot);
	  float pzrec = pz_tot;
	  
	  float p_resol = (e_tot-pmc)/pmc;
	  std::cout << "p_resol = " << p_resol << std::endl;
	  for (int ibin=0; ibin<nbins_eta; ++ibin){ 
	    if(etamc>eta[ibin] && etamc<eta[ibin+1]) histp[ibin]->Fill(p_resol); 
	  }
	} // Generated Tracks  
  
    }// event loop ends    
  
   TFile *fout_mom = new TFile(Form("%s/%s/mom/lfhcal_mom_%1.1f_%s_%s.root",output_dir.Data(),particle.Data(),mom,dist_dir_mom.Data(),particle.Data()),"recreate");
   fout_mom->cd();
   for (int ibin=0; ibin<nbins_eta; ++ibin) histp[ibin]->Write();
   fout_mom->Close();

}
