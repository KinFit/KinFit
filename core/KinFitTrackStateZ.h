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

/**
 * KinFitTrackStateZ.h
 *
 * Track state on a plane z = const, as used by forward spectrometers
 * (e.g. FairTrackParam in CBM): position (x, y) at z, slopes
 * tx = dx/dz, ty = dy/dz, and q/p, with its 5x5 covariance in the order
 * (x, y, tx, ty, q/p). Converts it into a KinFitParticle by following the
 * trajectory in a magnetic field (KinFitTrajectory):
 *
 *  - toParticle():   (1/p, theta, phi, R, Z) at the transverse point of
 *    closest approach to the z axis -- the standard KinFit track, for fits
 *    with the field (common vertex constraint).
 *  - toParticleAt(): the local state at the closest approach to a given
 *    point (e.g. a fitted decay vertex) as a straight line: momentum
 *    direction there, R/Z of that tangent line. For fits without a field
 *    whose momenta must be the ones at that point (4C with tracks from a
 *    displaced vertex).
 *
 * The covariance is propagated with the Jacobian of the conversion
 * (central differences, steps ~1e-3 sigma).
 *
 * Units: mm, MeV/c, Tesla; q/p in e/(MeV/c). The momentum points to +z.
 */

#pragma once

#include "KinFitParticle.h"

#include <TMatrixD.h>
#include <TVector3.h>

#include <limits>

class KinFitField;

class KinFitTrackStateZ {
public:
  KinFitTrackStateZ() = default;
  /** @param cov 5x5 covariance of (x, y, tx, ty, q/p) */
  KinFitTrackStateZ(double x, double y, double z, double tx, double ty,
                    double qp, const TMatrixD &cov);

  /** @brief KinFit particle at the transverse PCA to the z axis.
   * @return false if the PCA search did not converge (out stays unchanged) */
  bool toParticle(KinFitParticle &out, double mass,
                  const KinFitField *field) const;

  /** @brief KinFit particle at the closest approach to `point`, as the
   * straight tangent line there (see above). */
  bool toParticleAt(KinFitParticle &out, double mass,
                    const KinFitField *field, const TVector3 &point) const;

  /** @brief Choose the PCA to the z axis nearest to the plane z = zRef
   * (e.g. the target) for toParticle(). In a dipole field a low-pT track
   * can pass the z axis more than once; by default the PCA nearest to the
   * state's own plane is taken. NaN: back to the default. */
  void setReferenceZ(double zRef) { fZRef = zRef; }
  double getReferenceZ() const { return fZRef; }

  /** @brief Charge magnitude (default 1); the sign comes from q/p. */
  void setChargeMagnitude(double q) { fAbsCharge = q; }

  TVector3 getPosition() const { return TVector3(fS[0], fS[1], fZ); }
  /** @brief Momentum at the plane [MeV/c]. */
  TVector3 getMomentum() const;
  double getCharge() const;
  const TMatrixD &getCovariance() const { return fCov; }

private:
  double fS[5] = {0, 0, 0, 0, 0}; // x, y, tx, ty, q/p
  double fZ = 0;
  double fAbsCharge = 1.;
  double fZRef = std::numeric_limits<double>::quiet_NaN();
  TMatrixD fCov{5, 5};

  /** KinFit parameters for state s; point == nullptr: PCA to the z axis. */
  bool kinFitParams(const double s[5], const KinFitField *field,
                    const TVector3 *point, double out[5]) const;
  bool convert(KinFitParticle &out, double mass, const KinFitField *field,
               const TVector3 *point) const;
};
