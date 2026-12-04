//****************************************************************************
//*                    This file is part of KinFit.                          *
//*                                                                          *
//*             KinFit is distributed under the terms of the                 *
//*              GNU General Public License (GPL) version 3,                 *
//*                 copied verbatim in the file "LICENSE".                   *
//*                                                                          *
//*                             Copyright 2024                               *
//*             GSI Helmholtzzentrum für Schwerionenforschung                *
//*          This software is distributed under the terms of the             *
//*          GNU General Public Licence version 3 (GPL Version 3)            *
//*                                                                          *
//*     The copyright holders are listed in the file "COPYRIGHTHOLDERS".     *
//*               The authors are listed in the file "AUTHORS".              *
//****************************************************************************

#include "KinFitAnalyzer.h"
#include "KinFitDecayBuilder.h"
#include "KinFitField.h"

#include "TFile.h"

/**
 * @file KinFitAnalyzer.cxx
 * @brief Implementation of the high-level analysis workflow wrapper.
 */

KinFitAnalyzer::KinFitAnalyzer(TString inFileName, TString outFileName, int nEvents)
    : fEvents(nEvents), fVerbose(0),
      fCands_in(new TClonesArray("KinFitParticle")) {
  if (fVerbose > 0) {
    std::cout << "--------------- KinFitAnalyzer() -----------------"
              << std::endl;
  }

  fInFile.reset(TFile::Open(inFileName, "READ"));
  if (!fInFile || fInFile->IsZombie()) {
    std::cerr << "KinFitAnalyzer: cannot open input file " << inFileName
              << std::endl;
    fInFile.reset();
  } else {
    fInFile->GetObject("data", fTree);
    if (!fTree)
      std::cerr << "KinFitAnalyzer: no TTree 'data' in " << inFileName
                << std::endl;
  }

  foutFile.reset(TFile::Open(outFileName, "RECREATE"));
  if (!foutFile || foutFile->IsZombie()) {
    std::cerr << "KinFitAnalyzer: cannot open output file " << outFileName
              << std::endl;
    foutFile.reset();
  } else {
    // Created in the output file's directory, which owns and deletes it.
    fTree_out = new TTree("data_fitted", "output_tree");
  }
}

KinFitAnalyzer::~KinFitAnalyzer() {
  // Detach the input tree from fCands_in before either is destroyed.
  if (fTree)
    fTree->ResetBranchAddresses();
  if (foutFile && foutFile->IsOpen())
    foutFile->Close(); // deletes fTree_out
  if (fInFile)
    fInFile->Close(); // deletes fTree
}

void KinFitAnalyzer::setField(const KinFitField &field) {
  fField.reset(field.clone());
}

// Select and sort particles according to their PID.
void KinFitAnalyzer::selectCandidates() {
  if (fVerbose > 0) {
    std::cout << " ----------- KinFitAnalyzer::selectCandidates() -----------"
              << std::endl;
    std::cout << "" << std::endl;
  }

  int ntracks = fCands_in->GetEntries();

  fCandsFit.clear();
  std::vector<KinFitParticle> tempVec;

  for (size_t it = 0; it < fPids.size(); it++) {
    tempVec.clear();
    for (int j = 0; j < ntracks; j++) {
      KinFitParticle *cand = (KinFitParticle *)fCands_in->At(j);

      if (cand->getPid() == fPids[it]) {
        tempVec.push_back(*cand);
      }
    }
    fCandsFit.push_back(tempVec);

  } // end of PIDs loop
}

void KinFitAnalyzer::doFitterTask(TString task, std::vector<int> pids,
                                double mass, TLorentzVector lv,
                                KinFitParticle /*mother: unused, no 3C task*/) {
  if (fVerbose > 0) {
    std::cout << " ----------- KinFitAnalyzer::selectCandidates() -----------"
              << std::endl;
    std::cout << "" << std::endl;
    std::cout << "Task added: " << task << std::endl;
    std::cout << "" << std::endl;
  }

  if (!fTree || !fTree_out) {
    std::cerr << "KinFitAnalyzer::doFitterTask: no input tree or output already "
                 "written (call doFitterTask once per KinFitAnalyzer)"
              << std::endl;
    return;
  }

  // Read input tree
  int Event;
  TClonesArray *candsIn = fCands_in.get();
  fTree->SetBranchAddress("KinFitParticle", &candsIn);

  // Create output tree
  fTree_out->SetName("data_fitted");
  TString out_branchname = "cands_fitted";
  // Owned here; the output tree only stores its address and is written and
  // deleted (finish()) before this goes out of scope.
  std::unique_ptr<TClonesArray> fittedCandsOwner(
      new TClonesArray("KinFitParticle"));
  TClonesArray *fitted_cands = fittedCandsOwner.get();
  TClonesArray &fit_arrayRef = *fitted_cands;
  double Chi2, Prob;

  fTree_out->Branch("Event", &Event, "Event/I");
  fTree_out->Branch("KinFitParticle", "TClonesArray", &fitted_cands);
  fTree_out->Branch("Chi2", &Chi2, "Chi2/D");
  fTree_out->Branch("Prob", &Prob, "Prob/D");

  setPids(pids);

  KinFitDecayBuilder builder(task, fPids, lv, mass);
  builder.setVerbosity(fVerbose);
  if (fField)
    builder.setField(*fField);
  double vtx[3] = {0., 0., 0.};
  if (builder.hasVertex()) {
    fTree_out->Branch("VtxX", &vtx[0], "VtxX/D");
    fTree_out->Branch("VtxY", &vtx[1], "VtxY/D");
    fTree_out->Branch("VtxZ", &vtx[2], "VtxZ/D");
  }

  int entries = fTree->GetEntries();
  if (fEvents < entries && fEvents > 0)
    entries = fEvents;
  if (fVerbose > 1) {
    std::cout << "EntEvents to be analyzed: " << entries << std::endl;
  }

  // start of the event loop
  if (fVerbose > 1) {
    std::cout << "Start of event loop" << std::endl;
  }
  for (int i = 0; i < entries; i++) {
    fTree->GetEntry(i);
    Event = i;

    selectCandidates();

    // if not all particles are found, skip event
    bool isIncomplete = false;
    for (size_t it = 0; it < fPids.size(); it++) {
      if (fCandsFit[it].size() == 0) {
        isIncomplete = true;
        break;
      }
    }
    if (isIncomplete)
      continue;

    // initialize DecayBuilder
    builder.setInputCands(fCandsFit);
    builder.countCombis();

    builder.buildDecay();

    // get result from DecayBuilder
    std::vector<KinFitParticle> result;
    if (result.size() > 0)
      result.clear();
    builder.getFitCands(result);
    Chi2 = builder.getChi2();
    Prob = builder.getProbability();
    const TVector3 v = builder.getVertex();
    vtx[0] = v.X();
    vtx[1] = v.Y();
    vtx[2] = v.Z();

    // Fill output TClonesArray with fit result
    int ii = 0;
    if (fitted_cands->GetEntries() > 0)
      fitted_cands->Clear();
    if (Prob > 0) {
      for (size_t k = 0; k < result.size(); k++) {
        // Copy everything (charge, MC truth, ...), not only p, R, Z, cov.
        new (fit_arrayRef[ii]) KinFitParticle(result[k]);
        ii++;
      }

      fTree_out->Fill();
      fitted_cands->Clear();
    } else {
      std::cout << "no candidate found" << std::endl;
      continue;
    }

  } // end of event loop

  if (fVerbose > 0) {
    std::cout << "Event loop finished!" << std::endl;
  }
  finish();
  fTree->ResetBranchAddresses();
}

// Write output and close all resources.
void KinFitAnalyzer::finish() {
  foutFile->cd();
  fTree_out->Write();
  foutFile->Close(); // deletes fTree_out
  fTree_out = nullptr;
}