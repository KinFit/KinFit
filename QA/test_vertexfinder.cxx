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

// Tests for KinFitVertexFinder (straight lines) and KinFitVertexFinderField
// in a constant Bz (helices; replaces KinFitVertexFinderConstB)
// (helices in constant Bz).

#include "KinFitTest.h"
#include "ToyTracks.h"

#include "KinFitVertexFinder.h"
#include "KinFitVertexFinderField.h"
#include "KinFitFieldByZ.h"
#include "KinFitFieldUniform.h"
#include <TH1D.h>

namespace {

bool isFailureMarker(const TVector3 &v) {
  return v.X() < -999 && v.Y() < -999 && v.Z() < -999;
}

std::vector<KinFitParticle> straightTracksFrom(const TVector3 &v, int n,
                                               TRandom3 &rnd) {
  std::vector<KinFitParticle> cands;
  for (int t = 0; t < n; ++t) {
    TVector3 p;
    p.SetMagThetaPhi(rnd.Uniform(200, 1000), rnd.Uniform(0.3, 1.3),
                     rnd.Uniform(-TMath::Pi(), TMath::Pi()));
    TLorentzVector lv;
    lv.SetVectM(p, toy::kMassPion);
    cands.push_back(toy::exactTrack(lv, v, toy::Resolution()));
  }
  return cands;
}

std::vector<KinFitParticle> helixTracksFrom(const TVector3 &v, int n,
                                            double bz, double ptMin,
                                            double ptMax, TRandom3 &rnd) {
  std::vector<KinFitParticle> cands;
  for (int t = 0; t < n; ++t) {
    TVector3 p;
    p.SetPtThetaPhi(rnd.Uniform(ptMin, ptMax), rnd.Uniform(0.2, 2.9),
                    rnd.Uniform(-TMath::Pi(), TMath::Pi()));
    cands.push_back(
        toy::helixTrackAtPCA(v, p, (t % 2) ? -1 : 1, bz, toy::kMassPion));
  }
  return cands;
}

} // namespace

// ---------------------------------------------------------------------------
// KinFitVertexFinder
// ---------------------------------------------------------------------------

KF_TEST(lines_exact_intersection) {
  TRandom3 rnd(10);
  double worst = 0;
  for (int ev = 0; ev < 200; ++ev) {
    const TVector3 v(rnd.Uniform(-30, 30), rnd.Uniform(-30, 30),
                     rnd.Uniform(-60, 60));
    auto cands = straightTracksFrom(v, 2 + ev % 4, rnd);
    KinFitVertexFinder finder(cands);
    worst = std::max(worst, (finder.getVertex() - v).Mag());
  }
  kftest::info("worst |vertex - truth| = %g mm", worst);
  KF_CHECK(worst < 1e-4);
}

KF_TEST(lines_parallel_tracks_fail_cleanly) {
  std::vector<KinFitParticle> cands;
  for (int k = 0; k < 2; ++k) {
    TLorentzVector lv;
    lv.SetXYZM(0, 0, 500, toy::kMassPion);
    cands.emplace_back(lv, 1.0 + k, 0.0);
  }
  KinFitVertexFinder finder(cands);
  KF_CHECK(isFailureMarker(finder.getVertex()));
}

// Nearly parallel tracks (not exactly along z): the determinant is tiny but
// not exactly 0, which used to give a vertex far outside the detector.
KF_TEST(lines_nearly_parallel_fail_cleanly) {
  std::vector<KinFitParticle> cands;
  for (int k = 0; k < 2; ++k) {
    TLorentzVector lv;
    lv.SetXYZM(200, 100 + 1e-7 * k, 500, toy::kMassPion);
    cands.emplace_back(lv, 1.0 + k, 3.0);
  }
  KinFitVertexFinder finder(cands);
  KF_CHECK(isFailureMarker(finder.getVertex()));
}

// ---------------------------------------------------------------------------
// KinFitVertexFinderField in a constant Bz (helices)
// ---------------------------------------------------------------------------

KF_TEST(helix_exact_vertex) {
  TRandom3 rnd(42);
  double worstHelix = 0, bestLine = 1e9;
  for (int ev = 0; ev < 200; ++ev) {
    const TVector3 v(rnd.Uniform(-30, 30), rnd.Uniform(-30, 30),
                     rnd.Uniform(-50, 50));
    auto cands = helixTracksFrom(v, 3, 1.0, 150, 800, rnd);
    KinFitVertexFinderField helix(cands, 1.0);
    KinFitVertexFinder line(cands);
    worstHelix = std::max(worstHelix, (helix.getVertex() - v).Mag());
    bestLine = std::min(bestLine, (line.getVertex() - v).Mag());
  }
  kftest::info("worst helix |d| = %g mm, best straight-line |d| = %g mm",
               worstHelix, bestLine);
  KF_CHECK(worstHelix < 1e-4);
}

KF_TEST(helix_low_pt_loopers) {
  TRandom3 rnd(7);
  double worst = 0;
  for (int ev = 0; ev < 300; ++ev) {
    const TVector3 v(rnd.Uniform(-5, 5), rnd.Uniform(-5, 5),
                     rnd.Uniform(-20, 20));
    auto cands = helixTracksFrom(v, 3, 1.0, 20, 120, rnd);
    KinFitVertexFinderField finder(cands, 1.0);
    worst = std::max(worst, (finder.getVertex() - v).Mag());
  }
  kftest::info("worst |d| = %g mm", worst);
  KF_CHECK(worst < 1e-4);
}

KF_TEST(helix_negative_field) {
  TRandom3 rnd(43);
  double worst = 0;
  for (int ev = 0; ev < 100; ++ev) {
    const TVector3 v(rnd.Uniform(-30, 30), rnd.Uniform(-30, 30),
                     rnd.Uniform(-50, 50));
    auto cands = helixTracksFrom(v, 3, -0.7, 150, 800, rnd);
    KinFitVertexFinderField finder(cands, -0.7);
    worst = std::max(worst, (finder.getVertex() - v).Mag());
  }
  KF_CHECK(worst < 1e-4);
}

KF_TEST(helix_zero_field_equals_lines) {
  TRandom3 rnd(11);
  for (int ev = 0; ev < 50; ++ev) {
    const TVector3 v(rnd.Uniform(-30, 30), rnd.Uniform(-30, 30),
                     rnd.Uniform(-50, 50));
    auto cands = straightTracksFrom(v, 3, rnd);
    for (auto &c : cands)
      c.setCharge(1);
    KinFitVertexFinderField helix(cands, 0.0);
    KinFitVertexFinder line(cands);
    KF_CHECK_NEAR((helix.getVertex() - line.getVertex()).Mag(), 0, 1e-5);
  }
}

KF_TEST(helix_neutral_tracks_are_lines) {
  TRandom3 rnd(12);
  const TVector3 v(10, -5, 20);
  auto cands = straightTracksFrom(v, 3, rnd); // charge 0 by default
  KinFitVertexFinderField finder(cands, 1.0);
  KF_CHECK_NEAR((finder.getVertex() - v).Mag(), 0, 1e-4);
}

KF_TEST(helix_wrong_field_sign) {
  TRandom3 rnd(13);
  const TVector3 v(12, -8, 30);
  auto cands = helixTracksFrom(v, 3, 1.0, 150, 800, rnd);
  KinFitVertexFinderField wrong(cands, -1.0);
  KinFitVertexFinderField right(cands, 1.0, 20, 1e-5);
  const double before = (wrong.getVertex() - v).Mag();
  const double after = (right.getVertex() - v).Mag();
  kftest::info("wrong field: %g mm, right field: %g mm", before, after);
  KF_CHECK(before > 1e-2);
  KF_CHECK(right.isValid());
  KF_CHECK(after < 1e-4);
}

KF_TEST(helix_parallel_tracks_fail_cleanly) {
  std::vector<KinFitParticle> cands;
  for (int k = 0; k < 2; ++k) {
    TLorentzVector lv;
    lv.SetXYZM(0, 0, 500, toy::kMassPion);
    cands.emplace_back(lv, 1.0 + k, 0.0);
    cands.back().setCharge(1);
  }
  KinFitVertexFinderField finder(cands, 0.0);
  KF_CHECK(!finder.isValid());
}

// ---------------------------------------------------------------------------
// Neutral hits and KinFitVertexFinderField
// ---------------------------------------------------------------------------

// Neutral hits carry no vertex information and are skipped by all finders.
KF_TEST(finders_ignore_neutral_hits) {
  TRandom3 rnd(70);
  const auto ev = toy::lambdaEvent(rnd);
  std::vector<KinFitParticle> cands = {
      toy::exactTrack(ev.proton, ev.decayVertex, toy::Resolution()),
      toy::exactTrack(ev.pion, ev.decayVertex, toy::Resolution())};
  TLorentzVector g;
  g.SetXYZM(50, 80, 400, 0);
  std::vector<KinFitParticle> withNeutral = cands;
  // origin far away: as a line it would pull the vertex
  withNeutral.push_back(toy::neutralHit(g, TVector3(300, -200, 50), 1000.,
                                        toy::NeutralResolution(), nullptr,
                                        TVector3(300, -200, 50)));
  KF_CHECK_NEAR((KinFitVertexFinder(withNeutral).getVertex() -
                 KinFitVertexFinder(cands).getVertex()).Mag(), 0, 1e-9);
  KF_CHECK_NEAR((KinFitVertexFinderField(withNeutral, 0.).getVertex() -
                 KinFitVertexFinderField(cands, 0.).getVertex()).Mag(), 0,
                1e-9);
  KinFitVertexFinderField f(withNeutral);
  KF_CHECK(f.isValid());
  KF_CHECK(f.getNumberOfTracks() == 2);
  KF_CHECK_NEAR((f.getVertex() - ev.decayVertex).Mag(), 0, 1e-6);
}

// All tracks, exact input: the vertex is found for B = 0, constant Bz,
// constant By and a By(z) profile.
KF_TEST(field_finder_exact_vertex) {
  TH1D h("hBy", "", 60, -1000., 2000.);
  for (int i = 1; i <= 60; ++i)
    h.SetBinContent(i, 1.2 * std::exp(-0.5 * std::pow(
                                 (h.GetBinCenter(i) - 500.) / 300., 2)));
  const KinFitFieldUniform zero;
  const auto bz = KinFitFieldUniform::Bz(1.0);
  const auto by = KinFitFieldUniform::By(0.7);
  const KinFitFieldByZ byz(h);
  TRandom3 rnd(71);
  for (const KinFitField *f :
       {static_cast<const KinFitField *>(&zero),
        static_cast<const KinFitField *>(&bz),
        static_cast<const KinFitField *>(&by),
        static_cast<const KinFitField *>(&byz)}) {
    double worst = 0;
    for (int ev = 0; ev < 20; ++ev) {
      const TVector3 v(rnd.Gaus(0, 10), rnd.Gaus(0, 10), rnd.Uniform(0, 100));
      std::vector<KinFitParticle> cands;
      for (int k = 0; k < 4; ++k) {
        TLorentzVector lv;
        TVector3 p;
        p.SetMagThetaPhi(rnd.Uniform(300, 2000), rnd.Uniform(0.1, 0.6),
                         rnd.Uniform(-TMath::Pi(), TMath::Pi()));
        lv.SetVectM(p, toy::kMassPion);
        cands.push_back(toy::fieldTrack(lv, v, k % 2 ? 1 : -1, f,
                                        toy::Resolution()));
      }
      KinFitVertexFinderField finder(cands, f);
      KF_CHECK(finder.isValid());
      worst = std::max(worst, (finder.getVertex() - v).Mag());
    }
    kftest::info("worst |v - truth| = %g mm", worst);
    KF_CHECK(worst < 1e-3);
  }
}

// A non-converged run still provides an estimate (used as start value by
// the common-vertex fit; it used to make the fit fail).
KF_TEST(field_finder_estimate_without_convergence) {
  TRandom3 rnd(72);
  const auto bz = KinFitFieldUniform::Bz(1.0);
  const TVector3 v(1, 2, 30);
  std::vector<KinFitParticle> cands;
  for (int k = 0; k < 3; ++k) {
    TLorentzVector lv;
    TVector3 p;
    p.SetMagThetaPhi(300, 0.4, 1. + 2. * k);
    lv.SetVectM(p, toy::kMassPion);
    cands.push_back(toy::fieldTrack(lv, v, k % 2 ? 1 : -1, &bz,
                                    toy::Resolution()));
  }
  KinFitVertexFinderField f(cands, &bz, 1, 0.); // one iteration, tolerance 0
  KF_CHECK(!f.isValid());
  KF_CHECK(f.hasEstimate());
  KF_CHECK((f.getVertex() - v).Mag() < 50.);
  KinFitVertexFinderField one({cands[0]}, &bz);
  KF_CHECK(!one.hasEstimate());
}

KF_TEST_MAIN()
