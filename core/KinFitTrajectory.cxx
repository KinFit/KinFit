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

#include "KinFitTrajectory.h"
#include "KinFitField.h"

#include <TMath.h>

#include <algorithm>
#include <cmath>

namespace {
using Vec = KinFitTrajectory::Vec;
inline Vec add(const Vec &a, const Vec &b) {
  return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
inline Vec sub(const Vec &a, const Vec &b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline Vec mul(double f, const Vec &a) { return {f * a[0], f * a[1], f * a[2]}; }
inline double dot(const Vec &a, const Vec &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline Vec cross(const Vec &a, const Vec &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}
inline Vec unit(const Vec &a) {
  const double n = std::sqrt(dot(a, a));
  return n > 0 ? mul(1. / n, a) : a;
}
inline Vec fromT(const TVector3 &v) { return {v.X(), v.Y(), v.Z()}; }
inline void toT(const Vec &a, TVector3 &v) { v.SetXYZ(a[0], a[1], a[2]); }
} // namespace

KinFitTrajectory::KinFitTrajectory(const TVector3 &pos, const TVector3 &mom,
                                   double charge, const KinFitField *field)
    : fPos(fromT(pos)), fDir(unit(fromT(mom))), fP(mom.Mag()),
      fCharge(charge), fField(field) {
  init();
}

KinFitTrajectory KinFitTrajectory::fromTrackParameters(
    double invP, double theta, double phi, double R, double Z, double charge,
    const KinFitField *field) {
  const double sp = std::sin(phi), cp = std::cos(phi);
  const double st = std::sin(theta), ct = std::cos(theta);
  KinFitTrajectory t;
  t.fPos = {-R * sp, R * cp, Z};
  t.fDir = {st * cp, st * sp, ct};
  t.fP = 1. / invP;
  t.fCharge = charge;
  t.fField = field;
  t.fParams[0] = invP;
  t.fParams[1] = theta;
  t.fParams[2] = phi;
  t.fParams[3] = R;
  t.fParams[4] = Z;
  t.fHasParams = true;
  t.init();
  return t;
}

KinFitTrajectory::Vec KinFitTrajectory::field(const Vec &r) const {
  return fromT(fField->getField(r[0], r[1], r[2]));
}

void KinFitTrajectory::init() {
  fScale = (fP > 0) ? kKappa * fCharge / fP : 0.;
  fUniform = !fField || fField->isUniform() || fCharge == 0;
  fOmega = 0;
  if (fUniform && fField && fCharge != 0) {
    const Vec B = field(fPos);
    const double b = std::sqrt(dot(B, B));
    if (b > 0 && fScale != 0) {
      fAxis = mul(1. / b, B);
      fOmega = fScale * b;
      fTPar = dot(fDir, fAxis);
      fTPerp = sub(fDir, mul(fTPar, fAxis));
      fTCross = cross(fTPerp, fAxis);
    }
  }
}

void KinFitTrajectory::propagateRaw(double s, Vec &pos, Vec &dir,
                                    Vec *dDirDs) const {
  if (fUniform) {
    if (fOmega == 0) {
      pos = add(fPos, mul(s, fDir));
      dir = fDir;
      if (dDirDs)
        *dDirDs = {0., 0., 0.};
      return;
    }
    // t(s) = t_par b + t_perp cos(ws) + (t_perp x b) sin(ws)
    // r(s) = r0 + t_par b s + t_perp sin(ws)/w + (t_perp x b)(1 - cos(ws))/w
    const double ws = fOmega * s;
    const double c = std::cos(ws), sn = std::sin(ws);
    const double sinOverW = (std::abs(ws) < 1e-8) ? s : sn / fOmega;
    const double sh = std::sin(0.5 * ws);
    const double oneMinusCosOverW = 2. * sh * sh / fOmega;
    for (int i = 0; i < 3; ++i) {
      pos[i] = fPos[i] + fTPar * s * fAxis[i] + sinOverW * fTPerp[i] +
               oneMinusCosOverW * fTCross[i];
      dir[i] = fTPar * fAxis[i] + c * fTPerp[i] + sn * fTCross[i];
    }
    if (dDirDs)
      for (int i = 0; i < 3; ++i)
        (*dDirDs)[i] = fOmega * (-sn * fTPerp[i] + c * fTCross[i]);
    return;
  }

  propagateRK(s, rungeKuttaSteps(s), pos, dir, dDirDs);
}

int KinFitTrajectory::rungeKuttaSteps(double s) const {
  // Step size: at most fMaxStep and 1/20 of the radius at the start; the
  // number of steps depends only on |s| (smooth in the track parameters).
  double h = fMaxStep;
  const Vec B0 = field(fPos);
  const double curv = std::abs(fScale) * std::sqrt(dot(B0, B0));
  if (curv > 0)
    h = std::min(h, 0.05 / curv);
  return std::max(1, int(std::ceil(std::abs(s) / h)));
}

void KinFitTrajectory::rungeKuttaStep(Vec &r, Vec &t, double ds) const {
  auto accel = [&](const Vec &rr, const Vec &tt) {
    return mul(fScale, cross(tt, field(rr)));
  };
  const Vec k1r = t, k1t = accel(r, t);
  const Vec r2 = add(r, mul(0.5 * ds, k1r)), t2 = add(t, mul(0.5 * ds, k1t));
  const Vec k2r = t2, k2t = accel(r2, t2);
  const Vec r3 = add(r, mul(0.5 * ds, k2r)), t3 = add(t, mul(0.5 * ds, k2t));
  const Vec k3r = t3, k3t = accel(r3, t3);
  const Vec r4 = add(r, mul(ds, k3r)), t4 = add(t, mul(ds, k3t));
  const Vec k4r = t4, k4t = accel(r4, t4);
  for (int j = 0; j < 3; ++j) {
    r[j] += ds / 6. * (k1r[j] + 2. * k2r[j] + 2. * k3r[j] + k4r[j]);
    t[j] += ds / 6. * (k1t[j] + 2. * k2t[j] + 2. * k3t[j] + k4t[j]);
  }
  t = unit(t);
}

void KinFitTrajectory::propagateRK(double s, int n, Vec &pos, Vec &dir,
                                   Vec *dDirDs) const {
  const double ds = s / n;
  Vec r = fPos, t = fDir;
  for (int i = 0; i < n; ++i)
    rungeKuttaStep(r, t, ds);
  pos = r;
  dir = t;
  if (dDirDs)
    *dDirDs = mul(fScale, cross(t, field(r)));
}

void KinFitTrajectory::transportJacobian(double s, Vec &pos, Vec &dir,
                                         Vec &dPosDs, Vec &dDirDs,
                                         double dPos[3][5],
                                         double dDir[3][5]) const {
  if (!fUniform) {
    // Central differences at fixed step count (smooth in s and the
    // parameters). Steps: 1/p relative, angles [rad], lengths [mm]. The
    // s-derivatives are those of the discretised trajectory too: with a
    // field map RK4 is not exact, and t x B at the end differs from them by
    // up to ~1e-4 relative.
    const int n = rungeKuttaSteps(s);
    propagateRK(s, n, pos, dir, nullptr);
    {
      const double h = 1e-3;
      Vec rp, dp, rm, dm;
      propagateRK(s + h, n, rp, dp, nullptr);
      propagateRK(s - h, n, rm, dm, nullptr);
      for (int i = 0; i < 3; ++i) {
        dPosDs[i] = (rp[i] - rm[i]) / (2 * h);
        dDirDs[i] = (dp[i] - dm[i]) / (2 * h);
      }
    }
    for (int j = 0; j < 5; ++j) {
      const double h = j == 0 ? 1e-6 * std::abs(fParams[0])
                       : j <= 2 ? 1e-6
                                : 1e-4;
      double pp[5], pm[5];
      std::copy(fParams, fParams + 5, pp);
      std::copy(fParams, fParams + 5, pm);
      pp[j] += h;
      pm[j] -= h;
      KinFitTrajectory tp = fromTrackParameters(pp[0], pp[1], pp[2], pp[3],
                                                pp[4], fCharge, fField);
      KinFitTrajectory tm = fromTrackParameters(pm[0], pm[1], pm[2], pm[3],
                                                pm[4], fCharge, fField);
      tp.fMaxStep = tm.fMaxStep = fMaxStep;
      Vec rp, dp, rm, dm;
      tp.propagateRK(s, n, rp, dp, nullptr);
      tm.propagateRK(s, n, rm, dm, nullptr);
      for (int i = 0; i < 3; ++i) {
        dPos[i][j] = (rp[i] - rm[i]) / (2 * h);
        dDir[i][j] = (dp[i] - dm[i]) / (2 * h);
      }
    }
    return;
  }

  propagateRaw(s, pos, dir, &dDirDs);
  dPosDs = dir;
  // Reference state r0 = (-R sin(phi), R cos(phi), Z),
  // t0 = (sin(theta) cos(phi), sin(theta) sin(phi), cos(theta)), and its
  // derivatives.
  const double th = fParams[1], ph = fParams[2], R = fParams[3];
  const double st = std::sin(th), ct = std::cos(th);
  const double sp = std::sin(ph), cp = std::cos(ph);
  const Vec dtTheta = {ct * cp, ct * sp, -st};
  const Vec dtPhi = {-st * sp, st * cp, 0.};
  const Vec drPhi = {-R * cp, -R * sp, 0.};
  const Vec drR = {-sp, cp, 0.};

  // pos(s) - r0 and dir(s) are linear in t0:
  //   helix:    Lpos(t) = (t.b) s b + sin(ws)/w t_perp + (1-cos(ws))/w t_perp x b
  //             Ldir(t) = (t.b) b + cos(ws) t_perp + sin(ws) t_perp x b
  //   straight: Lpos(t) = s t, Ldir(t) = t
  const double ws = fOmega * s;
  const double c = std::cos(ws), sn = std::sin(ws);
  double sinOverW = s, oneMinusCosOverW = 0.;
  if (fOmega != 0) {
    sinOverW = (std::abs(ws) < 1e-8) ? s : sn / fOmega;
    const double sh = std::sin(0.5 * ws);
    oneMinusCosOverW = 2. * sh * sh / fOmega;
  }
  auto linear = [&](const Vec &t, Vec &lp, Vec &ld) {
    if (fOmega == 0) {
      lp = mul(s, t);
      ld = t;
      return;
    }
    const double tp = dot(t, fAxis);
    const Vec perp = sub(t, mul(tp, fAxis));
    const Vec crs = cross(perp, fAxis);
    for (int i = 0; i < 3; ++i) {
      lp[i] = tp * s * fAxis[i] + sinOverW * perp[i] + oneMinusCosOverW * crs[i];
      ld[i] = tp * fAxis[i] + c * perp[i] + sn * crs[i];
    }
  };

  Vec lp, ld;
  // 1/p: only the curvature w = kappa q |B| / p depends on it
  if (fOmega != 0) {
    const double dwdInvP = fOmega * fP; // kappa q |B|
    // d/dw of sin(ws)/w and (1 - cos(ws))/w; series for small ws
    double dS, dC;
    if (std::abs(ws) < 1e-3) {
      const double x2 = ws * ws;
      dS = s * s * ws * (-1. / 3. + x2 / 30.);
      dC = s * s * (0.5 - x2 / 8.);
    } else {
      const double sh = std::sin(0.5 * ws);
      dS = s * s * (ws * c - sn) / (ws * ws);
      dC = s * s * (ws * sn - 2. * sh * sh) / (ws * ws);
    }
    for (int i = 0; i < 3; ++i) {
      dPos[i][0] = dwdInvP * (dS * fTPerp[i] + dC * fTCross[i]);
      dDir[i][0] = dwdInvP * s * (-sn * fTPerp[i] + c * fTCross[i]);
    }
  } else {
    for (int i = 0; i < 3; ++i)
      dPos[i][0] = dDir[i][0] = 0.;
  }
  linear(dtTheta, lp, ld);
  for (int i = 0; i < 3; ++i) {
    dPos[i][1] = lp[i];
    dDir[i][1] = ld[i];
  }
  linear(dtPhi, lp, ld);
  for (int i = 0; i < 3; ++i) {
    dPos[i][2] = drPhi[i] + lp[i];
    dDir[i][2] = ld[i];
  }
  for (int i = 0; i < 3; ++i) {
    dPos[i][3] = drR[i];
    dPos[i][4] = i == 2 ? 1. : 0.;
    dDir[i][3] = dDir[i][4] = 0.;
  }
}

void KinFitTrajectory::closestApproachJacobian(const Vec &point, Approach &a,
                                               double sStart) const {
  Vec pos, dir, tangent, kappa;
  a.s = closestApproach(point, pos, dir, sStart);
  double Jp[3][5], Jd[3][5];
  transportJacobian(a.s, a.pos, a.dir, tangent, kappa, Jp, Jd);
  // g(s, x) = (pos(s) - point) . dir(s) = 0 at the closest approach:
  //   dg/ds = dPos/ds . dir + d . dDir/ds,   ds/dx = -(dg/dx) / (dg/ds)
  const Vec d = sub(a.pos, point);
  double gs = dot(tangent, a.dir) + dot(d, kappa);
  if (!(gs > 1e-12))
    gs = 1.; // not a minimum (should not happen at a converged search)
  for (int j = 0; j < 5; ++j) {
    double gj = 0;
    for (int i = 0; i < 3; ++i)
      gj += Jp[i][j] * a.dir[i] + d[i] * Jd[i][j];
    const double ds = -gj / gs;
    for (int i = 0; i < 3; ++i) {
      a.dPos[i][j] = Jp[i][j] + tangent[i] * ds;
      a.dDir[i][j] = Jd[i][j] + kappa[i] * ds;
    }
  }
  // dg/dpoint = -dir
  for (int j = 0; j < 3; ++j) {
    const double ds = a.dir[j] / gs;
    for (int i = 0; i < 3; ++i) {
      a.dPos[i][5 + j] = tangent[i] * ds;
      a.dDir[i][5 + j] = kappa[i] * ds;
    }
  }
}

void KinFitTrajectory::propagate(double s, TVector3 &pos, TVector3 &dir,
                                 TVector3 *dDirDs) const {
  Vec p, d, dt;
  propagateRaw(s, p, d, dDirDs ? &dt : nullptr);
  toT(p, pos);
  toT(d, dir);
  if (dDirDs)
    toT(dt, *dDirDs);
}

double KinFitTrajectory::closestApproach(const TVector3 &point, TVector3 &pos,
                                         TVector3 &dir) const {
  return closestApproach(point, pos, dir,
                         std::numeric_limits<double>::quiet_NaN());
}

double KinFitTrajectory::closestApproach(const TVector3 &point, TVector3 &pos,
                                         TVector3 &dir, double sStart) const {
  Vec p, d;
  const double s = closestApproach(fromT(point), p, d, sStart);
  toT(p, pos);
  toT(d, dir);
  return s;
}

double KinFitTrajectory::curvature(const Vec &at) const {
  if (fUniform)
    return std::abs(fOmega);
  const Vec B = field(at);
  return std::abs(fScale) * std::sqrt(dot(B, B));
}

double KinFitTrajectory::closestApproach(const Vec &point, Vec &pos, Vec &dir,
                                         double sStart) const {
  // Newton on g(s) = (r(s) - P) . t(s), g'(s) = 1 + (r - P) . dt/ds. Steps
  // are limited to a fraction of the radius (stay on the same turn) and
  // only taken where g' > 0 (minimum).
  double s = std::isfinite(sStart) ? sStart : dot(sub(point, fPos), fDir);
  const double curv = std::max(curvature(fPos), curvature(point));
  const double maxStep = curv > 0 ? 0.5 / curv : 1e30;

  // Strongly curved over the distance to the point (path > radius/2):
  // Newton from the straight-line estimate can end on another branch of the
  // curve. Without a warm start, scan the path coarsely for the branch
  // closest to the point first.
  const double chord = std::sqrt(dot(sub(point, fPos), sub(point, fPos)));
  if (!std::isfinite(sStart) && curv > 0 && chord * curv > 0.5) {
    const double rho = 1. / curv;
    const double range = 2. * chord + 2. * TMath::Pi() * rho;
    const double h = std::max(0.1 * rho, 1.);
    const int n = std::min(int(range / h) + 1, 4000);
    double best = 1e300;
    const double hs = range / n;
    if (fUniform) {
      for (int i = -n; i <= n; ++i) {
        const double si = i * hs;
        propagateRaw(si, pos, dir, nullptr);
        const Vec diff = sub(pos, point);
        const double d2 = dot(diff, diff);
        if (d2 < best) {
          best = d2;
          s = si;
        }
      }
    } else {
      // Runge-Kutta: march from the reference state in both directions
      // (propagating each scan point from the start costs O(n^2) steps)
      for (const double sign : {1., -1.}) {
        Vec r = fPos, t = fDir;
        for (int i = sign > 0 ? 0 : 1; i <= n; ++i) {
          if (i > 0) {
            // sub-steps of at most the Runge-Kutta step size
            const int m = std::max(1, rungeKuttaSteps(hs));
            for (int k = 0; k < m; ++k)
              rungeKuttaStep(r, t, sign * hs / m);
          }
          const Vec diff = sub(r, point);
          const double d2 = dot(diff, diff);
          if (d2 < best) {
            best = d2;
            s = sign * i * hs;
          }
        }
      }
    }
  }
  Vec dt;
  for (int iter = 0; iter < 50; ++iter) {
    propagateRaw(s, pos, dir, &dt);
    const Vec diff = sub(pos, point);
    const double g = dot(diff, dir);
    double gp = 1. + dot(diff, dt);
    if (gp < 0.1)
      gp = 1.; // not convex here: plain gradient step
    const double step = std::clamp(g / gp, -maxStep, maxStep);
    s -= step;
    if (std::abs(step) < 1e-10 * (1. + std::abs(s)))
      break;
  }
  propagateRaw(s, pos, dir, nullptr);
  return s;
}

bool KinFitTrajectory::trackParameters(double &invP, double &theta,
                                       double &phi, double &R,
                                       double &Z) const {
  // Newton on h(s) = r_T(s) . t_T(s), h' = |t_T|^2 + r_T . (dt/ds)_T
  Vec pos, dir, dt;
  double s = 0;
  const double tT2 = fDir[0] * fDir[0] + fDir[1] * fDir[1];
  if (tT2 > 0)
    s = -(fPos[0] * fDir[0] + fPos[1] * fDir[1]) / tT2;
  bool ok = tT2 == 0;
  // Steps limited to a quarter radius: find the nearest transverse PCA, not
  // one several turns (or metres of a curled track) away.
  const double curv = curvature(fPos);
  const double maxStep = curv > 0 ? 0.25 / curv : 1e30;
  s = std::clamp(s, -maxStep, maxStep);
  for (int iter = 0; iter < 200 && !ok; ++iter) {
    propagateRaw(s, pos, dir, &dt);
    const double h = pos[0] * dir[0] + pos[1] * dir[1];
    const double dT2 = dir[0] * dir[0] + dir[1] * dir[1];
    double hp = dT2 + pos[0] * dt[0] + pos[1] * dt[1];
    if (!(hp > 0))
      hp = dT2;
    if (!(hp > 0))
      break;
    const double step = std::clamp(h / hp, -maxStep, maxStep);
    s -= step;
    ok = std::abs(step) < 1e-10 * (1. + std::abs(s));
  }
  propagateRaw(s, pos, dir, nullptr);
  invP = 1. / fP;
  theta = std::atan2(std::sqrt(dir[0] * dir[0] + dir[1] * dir[1]), dir[2]);
  phi = std::atan2(dir[1], dir[0]);
  R = -pos[0] * std::sin(phi) + pos[1] * std::cos(phi);
  Z = pos[2];
  return ok;
}
