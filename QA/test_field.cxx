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

// Tests for the magnetic field models.

#include "KinFitTest.h"

#include "KinFitFieldByXZ.h"
#include "KinFitFieldByZ.h"
#include "KinFitFieldFunction.h"
#include "KinFitFieldGrid.h"
#include "KinFitFieldUniform.h"

#include <TH1D.h>
#include <TH2D.h>

#include <cmath>
#include <memory>
#include <vector>

KF_TEST(uniform) {
  const KinFitFieldUniform zero;
  KF_CHECK(zero.isUniform());
  KF_CHECK_NEAR(zero.getField(1, 2, 3).Mag(), 0, 0);
  const auto bz = KinFitFieldUniform::Bz(0.5);
  KF_CHECK_NEAR(bz.getField(10, -20, 300).Z(), 0.5, 0);
  const auto by = KinFitFieldUniform::By(-1.2);
  KF_CHECK_NEAR(by.getField(TVector3(0, 0, 0)).Y(), -1.2, 0);
  std::unique_ptr<KinFitField> c(by.clone());
  KF_CHECK_NEAR(c->getField(5, 5, 5).Y(), -1.2, 0);
}

// By(z): linear interpolation between bin centres, constant outside, and
// independent of the original histogram (copied).
KF_TEST(by_of_z_histogram) {
  auto h = std::make_unique<TH1D>("hBy", "", 10, 0., 1000.); // centres 50..950
  for (int i = 1; i <= 10; ++i)
    h->SetBinContent(i, 0.1 * i); // By = 0.1 at z = 50, 1.0 at z = 950
  const KinFitFieldByZ f(*h, 2.);
  h.reset();
  KF_CHECK(!f.isUniform());
  KF_CHECK_NEAR(f.getField(0, 0, 50.).Y(), 0.2, 1e-12);
  KF_CHECK_NEAR(f.getField(0, 0, 100.).Y(), 2 * 0.15, 1e-12);
  KF_CHECK_NEAR(f.getField(0, 0, -500.).Y(), 0.2, 1e-12);
  KF_CHECK_NEAR(f.getField(0, 0, 5000.).Y(), 2.0, 1e-12);
  KF_CHECK_NEAR(f.getField(7, 8, 100.).X(), 0, 0);
  KF_CHECK_NEAR(f.getField(7, 8, 100.).Z(), 0, 0);
  std::unique_ptr<KinFitField> c(f.clone());
  KF_CHECK_NEAR(c->getField(0, 0, 100.).Y(), 0.3, 1e-12);
}

// By(x, z): bilinear interpolation, clamped outside.
KF_TEST(by_of_xz_histogram) {
  TH2D h("hByXZ", "", 4, -200., 200., 5, 0., 1000.);
  for (int ix = 1; ix <= 4; ++ix)
    for (int iz = 1; iz <= 5; ++iz) {
      const double x = h.GetXaxis()->GetBinCenter(ix);
      const double z = h.GetYaxis()->GetBinCenter(iz);
      h.SetBinContent(ix, iz, 0.001 * x + 0.0005 * z); // bilinear itself
    }
  const KinFitFieldByXZ f(h);
  KF_CHECK_NEAR(f.getField(12., 0, 345.).Y(), 0.001 * 12 + 0.0005 * 345, 1e-12);
  // clamped to the outer bin centres x = +150, z = 900
  KF_CHECK_NEAR(f.getField(1000., 0, 5000.).Y(), 0.001 * 150 + 0.0005 * 900,
                1e-12);
}

KF_TEST(function) {
  const KinFitFieldFunction f(
      [](double x, double, double z) { return TVector3(0, 1e-3 * x, z); });
  KF_CHECK(!f.isUniform());
  KF_CHECK_NEAR(f.getField(100, 0, 7).Y(), 0.1, 1e-15);
  KF_CHECK_NEAR(f.getField(100, 0, 7).Z(), 7, 0);
  std::unique_ptr<KinFitField> c(f.clone());
  KF_CHECK_NEAR(c->getField(200, 0, 0).Y(), 0.2, 1e-15);
}

namespace {
/** Grid filled from f(x, y, z) at the grid points (local frame). */
KinFitFieldGrid makeGrid(TVector3 (*f)(double, double, double), int n,
                         double lo, double hi, KinFitFieldGrid::Symmetry sym,
                         const TVector3 &centre = TVector3()) {
  std::vector<float> bx, by, bz;
  const double h = (hi - lo) / (n - 1);
  for (int ix = 0; ix < n; ++ix)
    for (int iy = 0; iy < n; ++iy)
      for (int iz = 0; iz < n; ++iz) {
        const TVector3 b = f(lo + ix * h, lo + iy * h, lo + iz * h);
        bx.push_back(b.X());
        by.push_back(b.Y());
        bz.push_back(b.Z());
      }
  return KinFitFieldGrid(n, lo, hi, n, lo, hi, n, lo, hi, bx, by, bz, sym,
                         centre);
}
TVector3 linear(double x, double y, double z) {
  return TVector3(0.1 + 1e-3 * x, 0.5 - 2e-3 * y + 1e-3 * z, 1e-4 * x);
}
// dipole-like: By even in x, y, z; Bx odd in x and y; Bz odd in y and z
TVector3 dipole(double x, double y, double z) {
  return TVector3(1e-6 * x * y, 1. - 1e-6 * (x * x + y * y + z * z),
                  1e-6 * y * z);
}
} // namespace

// Trilinear interpolation is exact for a linear field; outside: B = 0;
// centre offset and scale.
KF_TEST(grid_interpolation) {
  const auto g =
      makeGrid(linear, 11, -100., 100., KinFitFieldGrid::Symmetry::None);
  KF_CHECK(!g.isUniform());
  for (const TVector3 &p : {TVector3(3.3, -47.1, 12.9), TVector3(-100, 100, 0),
                           TVector3(99.9, 0.1, -55.5)})
    KF_CHECK_NEAR((g.getField(p) - linear(p.X(), p.Y(), p.Z())).Mag(), 0,
                  1e-6);
  KF_CHECK_NEAR(g.getField(0, 0, 100.1).Mag(), 0, 0);
  KF_CHECK(!g.isInside(0, 0, 100.1));
  auto shifted = makeGrid(linear, 11, -100., 100.,
                          KinFitFieldGrid::Symmetry::None, TVector3(0, 0, 500));
  shifted.setScale(2.);
  KF_CHECK_NEAR((shifted.getField(10, 20, 530) - 2. * linear(10, 20, 30)).Mag(),
                0, 1e-6);
  std::unique_ptr<KinFitField> c(shifted.clone()); // shares the grid data
  KF_CHECK_NEAR((c->getField(10, 20, 530) - shifted.getField(10, 20, 530)).Mag(),
                0, 0);
}

// Octant / quadrant / half maps reproduce the full dipole-like field.
KF_TEST(grid_mirror_symmetries) {
  const auto full =
      makeGrid(dipole, 21, -100., 100., KinFitFieldGrid::Symmetry::None);
  const auto xyz =
      makeGrid(dipole, 11, 0., 100., KinFitFieldGrid::Symmetry::MirrorXYZ);
  // MirrorX needs y, z over the full range: separate grid
  std::vector<float> bx, by, bz;
  for (int ix = 0; ix < 11; ++ix)
    for (int iy = 0; iy < 21; ++iy)
      for (int iz = 0; iz < 21; ++iz) {
        const TVector3 b = dipole(ix * 10., -100. + iy * 10., -100. + iz * 10.);
        bx.push_back(b.X());
        by.push_back(b.Y());
        bz.push_back(b.Z());
      }
  const KinFitFieldGrid half(11, 0., 100., 21, -100., 100., 21, -100., 100.,
                             bx, by, bz, KinFitFieldGrid::Symmetry::MirrorX);
  std::vector<float> qx, qy, qz;
  for (int ix = 0; ix < 11; ++ix)
    for (int iy = 0; iy < 11; ++iy)
      for (int iz = 0; iz < 21; ++iz) {
        const TVector3 b = dipole(ix * 10., iy * 10., -100. + iz * 10.);
        qx.push_back(b.X());
        qy.push_back(b.Y());
        qz.push_back(b.Z());
      }
  const KinFitFieldGrid quad(11, 0., 100., 11, 0., 100., 21, -100., 100., qx,
                             qy, qz, KinFitFieldGrid::Symmetry::MirrorXY);
  double worst = 0;
  for (double px : {-70., 30.})
    for (double py : {-40., 60.})
      for (double pz : {-80., 20.}) {
        const TVector3 ref = full.getField(px, py, pz);
        for (const KinFitFieldGrid *g : {&half, &quad, &xyz})
          worst = std::max(worst, (g->getField(px, py, pz) - ref).Mag());
      }
  KF_CHECK_NEAR(worst, 0, 1e-6);
}

KF_TEST_MAIN()
