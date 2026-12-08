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

#include "KinFitTrackStateZ.h"
#include "KinFitTrajectory.h"

#include <TLorentzVector.h>
#include <TVector2.h>

#include <cmath>

KinFitTrackStateZ::KinFitTrackStateZ(double x, double y, double z, double tx,
                                     double ty, double qp,
                                     const TMatrixD &cov)
    : fS{x, y, tx, ty, qp}, fZ(z) {
  if (cov.GetNrows() == 5 && cov.GetNcols() == 5)
    fCov = cov;
}

TVector3 KinFitTrackStateZ::getMomentum() const {
  const double p = fS[4] != 0 ? 1. / std::abs(fS[4]) : 0.;
  const double n = std::sqrt(1. + fS[2] * fS[2] + fS[3] * fS[3]);
  return TVector3(p * fS[2] / n, p * fS[3] / n, p / n);
}

double KinFitTrackStateZ::getCharge() const {
  return fS[4] < 0 ? -fAbsCharge : fAbsCharge;
}

bool KinFitTrackStateZ::kinFitParams(const double s[5],
                                     const KinFitField *field,
                                     const TVector3 *point,
                                     double out[5]) const {
  if (s[4] == 0)
    return false;
  const double p = 1. / std::abs(s[4]);
  const double n = std::sqrt(1. + s[2] * s[2] + s[3] * s[3]);
  const TVector3 mom(p * s[2] / n, p * s[3] / n, p / n);
  const double q = s[4] < 0 ? -fAbsCharge : fAbsCharge;
  const KinFitTrajectory t(TVector3(s[0], s[1], fZ), mom, q, field);
  if (!point) {
    if (!std::isfinite(fZRef))
      return t.trackParameters(out[0], out[1], out[2], out[3], out[4]);
    // start the PCA search from the plane z = zRef
    TVector3 pos, dir;
    double sz = (fZRef - fZ) * n; // straight-line estimate
    for (int i = 0; i < 50; ++i) {
      t.propagate(sz, pos, dir);
      if (std::abs(dir.Z()) < 1e-6)
        return false;
      const double step = (pos.Z() - fZRef) / dir.Z();
      sz -= step;
      if (std::abs(step) < 1e-9 * (1. + std::abs(sz)))
        break;
    }
    t.propagate(sz, pos, dir);
    const KinFitTrajectory r(pos, p * dir, q, field);
    return r.trackParameters(out[0], out[1], out[2], out[3], out[4]);
  }
  TVector3 pos, dir;
  t.closestApproach(*point, pos, dir);
  // tangent line through pos along dir, as KinFit (R, Z)
  const double th = dir.Theta(), ph = dir.Phi();
  const double sp = std::sin(ph), cp = std::cos(ph);
  const double st = std::sin(th), ct = std::cos(th);
  out[0] = 1. / p;
  out[1] = th;
  out[2] = ph;
  out[3] = -pos.X() * sp + pos.Y() * cp;
  out[4] = pos.Z();
  if (std::abs(st) > 1e-12)
    out[4] -= ct / st * (pos.X() * cp + pos.Y() * sp);
  return true;
}

bool KinFitTrackStateZ::convert(KinFitParticle &out, double mass,
                                const KinFitField *field,
                                const TVector3 *point) const {
  double k0[5];
  if (!kinFitParams(fS, field, point, k0))
    return false;

  // Jacobian d(1/p, theta, phi, R, Z) / d(x, y, tx, ty, q/p)
  TMatrixD J(5, 5);
  for (int j = 0; j < 5; ++j) {
    const double sigma = std::sqrt(std::max(fCov(j, j), 0.));
    const double floor = j < 2 ? 1e-3 : (j < 4 ? 1e-6 : 1e-6 * std::abs(fS[4]));
    const double h = std::max(1e-3 * sigma, floor);
    double sp[5], sm[5], kp[5], km[5];
    std::copy(fS, fS + 5, sp);
    std::copy(fS, fS + 5, sm);
    sp[j] += h;
    sm[j] -= h;
    if (!kinFitParams(sp, field, point, kp) ||
        !kinFitParams(sm, field, point, km))
      return false;
    for (int i = 0; i < 5; ++i) {
      double d = kp[i] - km[i];
      if (i == 2)
        d = TVector2::Phi_mpi_pi(d);
      J(i, j) = d / (2 * h);
    }
  }
  const TMatrixD cov(J, TMatrixD::kMult,
                     TMatrixD(fCov, TMatrixD::kMultTranspose, J));

  const double p = 1. / k0[0];
  TLorentzVector lv;
  lv.SetXYZM(p * std::sin(k0[1]) * std::cos(k0[2]),
             p * std::sin(k0[1]) * std::sin(k0[2]), p * std::cos(k0[1]),
             mass);
  KinFitParticle kp(lv, k0[3], k0[4]);
  kp.setCharge(getCharge());
  TMatrixD sym(5, 5);
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j)
      sym(i, j) = 0.5 * (cov(i, j) + cov(j, i));
  kp.setCovariance(sym);
  out = kp;
  return true;
}

bool KinFitTrackStateZ::toParticle(KinFitParticle &out, double mass,
                                   const KinFitField *field) const {
  return convert(out, mass, field, nullptr);
}

bool KinFitTrackStateZ::toParticleAt(KinFitParticle &out, double mass,
                                     const KinFitField *field,
                                     const TVector3 &point) const {
  return convert(out, mass, field, &point);
}
