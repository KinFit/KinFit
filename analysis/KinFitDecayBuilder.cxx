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

#include "KinFitDecayBuilder.h"
#include "KinFitField.h"
#include "KinFitter.h"

/**
 * @file KinFitDecayBuilder.cxx
 * @brief Implementation of candidate combinatorics and best-fit selection.
 */

KinFitDecayBuilder::KinFitDecayBuilder(TString task, std::vector<int> pids,
                                   TLorentzVector lv, double mass)
    : fTask(task), fPids(pids), fVerbose(0)

{
  if (fVerbose > 0) {
    std::cout << "--------------- KinFitDecayBuilder() -----------------"
              << std::endl;
  }

  setIniSys(lv);
  setMass(mass);
}

void KinFitDecayBuilder::setField(const KinFitField &field) {
  fField.reset(field.clone());
}

namespace {
/** Split "<base>+Vertex" (or "+Vtx") into base task and vertex flag. */
TString baseTask(const TString &task, bool &plusVertex) {
  for (const char *suffix : {"+Vertex", "+Vtx"})
    if (task.EndsWith(suffix)) {
      plusVertex = true;
      return TString(task(0, task.Length() - TString(suffix).Length()));
    }
  plusVertex = false;
  return task;
}
} // namespace

bool KinFitDecayBuilder::hasVertex() const {
  bool plusVertex;
  const TString base = baseTask(fTask, plusVertex);
  return plusVertex || base == "Vertex" || base == "MassVtx";
}

void KinFitDecayBuilder::countCombis() {
  if (fVerbose > 0) {
    std::cout
        << "--------------- KinFitDecayBuilder::countCombis() -----------------"
        << std::endl;
  }
  fCombiCounter = 0;
  // Determine the number of combinations of the input particles
  fTotalCombis = 1;
  if (particleCounter.size() > 0)
    particleCounter.clear();
  for (size_t i = 0; i < fPids.size(); i++) {
    fTotalCombis *= fCands[i].size();
    particleCounter.push_back(0);
  }
}

void KinFitDecayBuilder::buildDecay() {
  if (fVerbose > 0) {
    std::cout
        << "--------------- KinFitDecayBuilder::buildDecay() -----------------"
        << std::endl;
  }
  if (fVerbose > 1) {
    std::cout << "Combi counter: " << fCombiCounter
              << " total Combos: " << fTotalCombis << std::endl;
    std::cout << "Task is " << fTask << std::endl;
  }

  // Select best combination according to fit probability.
  fBestProb = 0;
  fBestChi2 = 1e6;

  while (fCombiCounter < (fTotalCombis)) {
    // Take one combination of particles
    fillFitCands();

    // Check if correct number of particles
    if (fFitCands.size() != fPids.size()) {
      if (fVerbose > 1)
        std::cout << "wrong number of particles" << std::endl;
      fCombiCounter++;
      continue;
    }
    // Check for double usage of same particle
    if (doubleParticle) {
      if (fVerbose > 1)
        std::cout << "particle used twice" << std::endl;
      continue;
    }
    // Execute the task chosen by the user.
    doFit();

    if (fVerbose > 1) {
      std::cout << "Combi counter: " << fCombiCounter
                << " total Combos: " << fTotalCombis << std::endl;
      std::cout << "fit finished" << std::endl;
    }
  }
}

Bool_t KinFitDecayBuilder::doFit() {
  if (fVerbose > 0) {
    std::cout << "--------------- KinFitDecayBuilder::doFit() -----------------"
              << std::endl;
  }
  KinFitter Fitter(fFitCands);
  if (fField)
    Fitter.setField(*fField);
  bool plusVertex;
  const TString task = baseTask(fTask, plusVertex);
  const bool canAddVertex =
      task == "4C" || task == "MM" || task == "MissingMass" ||
      task == "Mom" || task == "MissingParticle";
  if (plusVertex && !canAddVertex) {
    std::cerr << "KinFitDecayBuilder: task \"" << fTask << "\" not available"
              << " (\"+Vertex\" only with 4C, MissingMass, MissingParticle)"
              << std::endl;
    return kFALSE;
  }
  if (task == "4C")
    Fitter.add4Constraint(fIniSys);
  else if (task == "Vertex")
    Fitter.addVertexConstraint();
  else if (task == "MassVtx")
    Fitter.addMassVtxConstraint(fMass);
  else if (task == "MM" || task == "MissingMass")
    Fitter.addMissingMassConstraint(fIniSys, fMass);
  else if (task == "Mom" || task == "MissingParticle")
    Fitter.addMissingParticleConstraint(fIniSys, fMass);
  else if (task == "Mass") {
    Fitter.addMassConstraint(fMass);
  } else {
    std::cerr << "KinFitDecayBuilder: task \"" << fTask << "\" not available"
              << std::endl;
    return kFALSE;
  }
  if (plusVertex)
    Fitter.addCommonVertexConstraint();

  if (Fitter.fit()) {
    if (fVerbose > 1) {
      std::cout << "fit successful" << std::endl;
    }
    if (Fitter.getProb() > fBestProb) {
      fBestProb = Fitter.getProb();
      fBestChi2 = Fitter.getChi2();
      fBestVertex = hasVertex() ? Fitter.getVertex() : TVector3();
      if (fOutputCands.size() != 0)
        fOutputCands.clear();
      Fitter.getDaughters(fOutputCands);
    }
    return kTRUE;
  } else {
    if (fVerbose > 1) {
      std::cout << "fit not successful" << std::endl;
    }
    return kFALSE;
  }
}

void KinFitDecayBuilder::fillFitCands() {
  if (fVerbose > 0) {
    std::cout
        << "--------------- KinFitDecayBuilder::fillFitCands() -----------------"
        << std::endl;
  }

  if (fFitCands.size() > 0)
    fFitCands.clear();
  doubleParticle = false;

  for (size_t i = 0; i < fPids.size(); i++) {
    checkDoubleParticle(i);
    if (fVerbose > 1)
      std::cout << "particle counter " << i << " is " << particleCounter[i]
                << " now" << std::endl;
    fFitCands.push_back(fCands[i][particleCounter[i]]);
    if (fVerbose > 1)
      std::cout << "fill in pid " << fPids[i] << std::endl;
  }
  int a = fPids.size() - 1;
  if (fVerbose > 1)
    std::cout << "particle counter " << a << " is " << particleCounter[a]
              << " now" << std::endl;
  while (particleCounter[a] == (((int)fCands[a].size()) - 1)) {
    particleCounter[a] = 0;
    if (fVerbose > 1)
      std::cout << "particle counter " << a << " is " << particleCounter[a]
                << " now" << std::endl;
    a--;
    if (a < 0) {
      if (!(fCombiCounter == fTotalCombis - 1))
        if (fVerbose > 1)
          std::cout << "counted wrong: " << fCombiCounter
                    << " != " << fTotalCombis << std::endl;
      break;

      a = 1e6;
    }
  }
  if (a >= 0) { // a < 0: all combinations done; do not write before the start
    particleCounter[a]++;
    if (fVerbose > 1)
      std::cout << "particle counter " << a << " is " << particleCounter[a]
                << " now" << std::endl;
  }
  fCombiCounter++;

  if (doubleParticle && (fCombiCounter < fTotalCombis))
    fillFitCands(); // If some particle has been filled more than once into
                    // fFitCands, repeat with the next combination.
}

void KinFitDecayBuilder::checkDoubleParticle(size_t i) {
  if (fVerbose > 0) {
    std::cout << "--------------- KinFitDecayBuilder::checkDoubleParticle() "
                 "-----------------"
              << std::endl;
  }
  for (size_t j = 0; j < i; j++) {
    if ((fPids[j] == fPids[i]) && (particleCounter[j] == particleCounter[i])) {
      if (fVerbose > 1)
        std::cout << "double particle" << std::endl;
      doubleParticle = true;
    }
  }
  if (fVerbose > 1) {
    std::cout << "no double particle" << std::endl;
  }
}