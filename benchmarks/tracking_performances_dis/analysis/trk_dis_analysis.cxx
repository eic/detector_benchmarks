#include <fstream>
#include <iostream>
#include <string>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <Math/Vector3D.h>
#include <Math/Vector4D.h>
#include <Math/RotationY.h>
#include <TMath.h>
#include <TVector3.h>
#include <TLorentzVector.h>

#include "fmt/color.h"
#include "fmt/core.h"

#include "nlohmann/json.hpp"

#include <podio/Reader.h>
#include <edm4hep/MCParticleCollection.h>
#include <edm4eic/MCRecoTrackParticleLinkCollection.h>
#include <edm4eic/ReconstructedParticleCollection.h>

R__LOAD_LIBRARY(podioIO)
R__LOAD_LIBRARY(edm4hep)
R__LOAD_LIBRARY(edm4eic)

void trk_dis_analysis(const std::string& config_name)
{
    // Read our configuration
    std::ifstream  config_file{config_name};
    nlohmann::json config;
    config_file >> config;

    const std::string rec_file      = config["rec_file"];
    const std::string detector      = config["detector"];
    const std::string output_prefix = config["output_prefix"];
    const int         ebeam         = config["ebeam"];
    const int         pbeam         = config["pbeam"];
    const int         Q2_min        = config["Min_Q2"];

    fmt::print(fmt::emphasis::bold | fg(fmt::color::forest_green),
                "Running DIS tracking analysis...\n");
    fmt::print(" - Detector package: {}\n", detector);
    fmt::print(" - input file: {}\n", rec_file);
    fmt::print(" - output prefix for histograms: {}\n", output_prefix);
    fmt::print(" - ebeam: {}\n", ebeam);
    fmt::print(" - pbeam: {}\n", pbeam);
    fmt::print(" - Minimum Q2: {}\n", Q2_min);

    //--------------------------------------------------------------------------------------------------------------------------------------------

    // Set output file for the histograms
    std::string output_name_hists = fmt::format("{}.root", output_prefix);
    cout << "Output file for histograms = " << output_name_hists << endl;
    TFile* ofile = new TFile(output_name_hists.c_str(), "RECREATE");

    //--------------------------------------------------------------------------------------------------------------------------------------------

    // Set up input file reader (TTree or RNTuple)
    auto reader = podio::makeReader(rec_file);
    const auto n_events = reader.getEvents();
    ofile->cd(); // opening the input changes gDirectory; keep histograms in the output file

    //--------------------------------------------------------------------------------------------------------------------------------------------
    // Define Histograms

    //Eta distribution of generated charged particles
    TH1 *h1a = new TH1D("h1a","Generated Charged Particles",100,-4,4);
    h1a->GetXaxis()->SetTitle("#eta_{gen.}");h1a->GetXaxis()->CenterTitle();
    h1a->SetLineColor(kTeal);h1a->SetLineWidth(2);

    TH1 *h1a1 = new TH1D("h1a1","Generated Charged Particles",100,-4,4);  //Minimum momentum cut of Pt > 200 MeV/c
    h1a1->GetXaxis()->SetTitle("#eta_{gen.}");h1a1->GetXaxis()->CenterTitle();
    h1a1->SetLineColor(kRed);h1a1->SetLineWidth(2);

    TH1 *h1a2 = new TH1D("h1a2","Generated Charged Particles",100,-4,4);  //Minimum momentum cut of Pt > 500 MeV/c
    h1a2->GetXaxis()->SetTitle("#eta_{gen.}");h1a2->GetXaxis()->CenterTitle();
    h1a2->SetLineColor(kBlack);h1a2->SetLineWidth(2);
    h1a2->SetFillColor(kBlack);h1a2->SetFillStyle(3244);

    //Eta distribution of reconstructed real-seeded tracks (charged particles)
    TH1 *h1b = new TH1D("h1b","Reconstructed Real-seeded tracks",100,-4,4);
    h1b->GetXaxis()->SetTitle("#eta_{rec.}");h1b->GetXaxis()->CenterTitle();
    h1b->SetLineColor(kGreen);h1b->SetLineWidth(2);

    TH1 *h1b1 = new TH1D("h1b1","Reconstructed Real-seeded tracks",100,-4,4); //Minimum momentum cut of Pt > 200 MeV/c
    h1b1->GetXaxis()->SetTitle("#eta_{rec.}");h1b1->GetXaxis()->CenterTitle();
    h1b1->SetLineColor(kBlue);h1b1->SetLineWidth(2);

    TH1 *h1b2 = new TH1D("h1b2","Reconstructed Real-seeded tracks",100,-4,4); //Minimum momentum cut of Pt > 500 MeV/c
    h1b2->GetXaxis()->SetTitle("#eta_{rec.}");h1b2->GetXaxis()->CenterTitle();
    h1b2->SetLineColor(kRed);h1b2->SetLineWidth(2);
    h1b2->SetMarkerColor(kRed);h1b2->SetMarkerStyle(kFullCrossX);

    //Eta distribution of reconstructed truth-seeded tracks (charged particles)
    TH1 *h1c = new TH1D("h1c","Reconstructed Truth-seeded tracks",100,-4,4);
    h1c->GetXaxis()->SetTitle("#eta_{rec.}");h1c->GetXaxis()->CenterTitle();
    h1c->SetLineColor(kRed);h1c->SetLineWidth(2);

    TH1 *h1c1 = new TH1D("h1c1","Reconstructed Truth-seeded tracks",100,-4,4); //Minimum momentum cut of Pt > 200 MeV/c
    h1c1->GetXaxis()->SetTitle("#eta_{rec.}");h1c1->GetXaxis()->CenterTitle();
    h1c1->SetLineColor(kOrange);h1c1->SetLineWidth(2);

    TH1 *h1c2 = new TH1D("h1c2","Reconstructed Truth-seeded tracks",100,-4,4); //Minimum momentum cut of Pt > 500 MeV/c
    h1c2->GetXaxis()->SetTitle("#eta_{rec.}");h1c2->GetXaxis()->CenterTitle();
    h1c2->SetLineColor(kMagenta);h1c2->SetLineWidth(2);
    h1c2->SetMarkerColor(kMagenta);h1c2->SetMarkerStyle(kFullCrossX);

    //Track purity
    TH1 *h2a = new TH1D("h2a","Real-seeded tracks purity",100,0,1.1);
    h2a->GetXaxis()->SetTitle("Fraction of track measurements from a given MC Particle");h2a->GetXaxis()->CenterTitle();
    h2a->GetYaxis()->SetTitle("Number of Tracks");h2a->GetYaxis()->CenterTitle();
    h2a->SetLineColor(kBlack);h2a->SetLineWidth(2);

    TH1 *h2b = new TH1D("h2b","Truth-seeded tracks purity",100,0,1.1);
    h2b->GetXaxis()->SetTitle("Fraction of track measurements from a given MC Particle");h2b->GetXaxis()->CenterTitle();
    h2b->GetYaxis()->SetTitle("Number of Tracks");h2b->GetYaxis()->CenterTitle();
    h2b->SetLineColor(kBlack);h2b->SetLineWidth(2);

    //Define additional variables
    TLorentzVector gen_vec;
    TVector3 gen_vertex;

    TLorentzVector rec_vec;
    TVector3 track_vec; //Reconstructed track momentum vector
    int counter(0);

    //Collections to read (only these are unpacked from file)
    const std::vector<std::string> collections = {
        "MCParticles", "ReconstructedChargedParticles", "ReconstructedTruthSeededChargedParticles",
        "CentralCKFTrackLinks", "CentralCKFTruthSeededTrackLinks"};

    //Loop over events
    std::cout<<"Analyzing "<<n_events<<" events!"<<std::endl;
    for (size_t ievent = 0; ievent < n_events; ievent++) {

	    if(counter%100==0) std::cout<<"Analyzing event "<<counter<<std::endl;
	    counter++;

        const auto event = reader.readEvent(ievent, collections);
        const auto& mcparticles = event.get<edm4hep::MCParticleCollection>("MCParticles");
        // Reconstructed real-seeded and truth-seeded tracks (charged particles)
        const auto& rec_particles = event.get<edm4eic::ReconstructedParticleCollection>("ReconstructedChargedParticles");
        const auto& rec_ts_particles = event.get<edm4eic::ReconstructedParticleCollection>("ReconstructedTruthSeededChargedParticles");
        // Hit-based track to MC Particle links
        const auto& track_links = event.get<edm4eic::MCRecoTrackParticleLinkCollection>("CentralCKFTrackLinks"); //Real-seeded tracking
        const auto& track_links_ts = event.get<edm4eic::MCRecoTrackParticleLinkCollection>("CentralCKFTruthSeededTrackLinks"); //Truth-seeded tracking

        //Loop over generated particles
        for(const auto& mcp : mcparticles){

            auto charge = mcp.getCharge();
            auto status = mcp.getGeneratorStatus();

            //Require final-state, charged particle (no secondaries)
            if(status==1 && fabs(charge) > 0.01 ){
                const auto& mom = mcp.getMomentum();
                const auto& vtx = mcp.getVertex();
                gen_vec.SetXYZM(mom.x,mom.y,mom.z,mcp.getMass());
                gen_vertex.SetXYZ(vtx.x,vtx.y,vtx.z);

                //Fill eta histogram
                h1a->Fill(gen_vec.Eta());
                if( gen_vec.Pt()>0.2 ) h1a1->Fill(gen_vec.Eta());
                if( gen_vec.Pt()>0.5 ) h1a2->Fill(gen_vec.Eta());
            }
        } //End loop over generated particles

        //Loop over reconstructed real-seeded charged particles (copy of tracks with PID info)
        for(const auto& rec : rec_particles){

            const auto& mom = rec.getMomentum();
            rec_vec.SetXYZM(mom.x,mom.y,mom.z,rec.getMass());

            //Fill histograms
            h1b->Fill(rec_vec.Eta());
            if( rec_vec.Pt() > 0.2 ) h1b1->Fill(rec_vec.Eta());
            if( rec_vec.Pt() > 0.5 ) h1b2->Fill(rec_vec.Eta());

        } //End loop over reconstructed particles

        //Loop over reconstructed truth-seeded charged particles (copy of tracks with PID info)
        for(const auto& rec : rec_ts_particles){

            const auto& mom = rec.getMomentum();
            rec_vec.SetXYZM(mom.x,mom.y,mom.z,rec.getMass());

            //Fill histograms
            h1c->Fill(rec_vec.Eta());
            if( rec_vec.Pt() > 0.2 ) h1c1->Fill(rec_vec.Eta());
            if( rec_vec.Pt() > 0.5 ) h1c2->Fill(rec_vec.Eta());

        } //End loop over reconstructed particles

        // Loop over hit-based links
        for(const auto& link : track_links){

            auto link_weight = link.getWeight();
            h2a->Fill(link_weight);

        } //End loop over hit links

        // Loop over truth-seeded hit-based links
        for(const auto& link : track_links_ts){

            auto link_weight = link.getWeight();
            h2b->Fill(link_weight);

        } //End loop over hit links

    } //End loop over events

    //--------------------------------------------------------------------------------------------------------------------------------------------

    ofile->Write(); // Write histograms to file
    ofile->Close(); // Close output file

}
