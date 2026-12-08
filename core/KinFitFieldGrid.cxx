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

#include "KinFitFieldGrid.h"

#include <cmath>
#include <stdexcept>
#include <string>

KinFitFieldGrid::KinFitFieldGrid(int nx, double xmin, double xmax, int ny,
                                 double ymin, double ymax, int nz,
                                 double zmin, double zmax,
                                 std::vector<float> bx, std::vector<float> by,
                                 std::vector<float> bz, Symmetry symmetry,
                                 const TVector3 &centre, double scale)
    : fSymmetry(symmetry), fCx(centre.X()), fCy(centre.Y()), fCz(centre.Z()),
      fScale(scale) {
  auto d = std::make_shared<Data>();
  const int n[3] = {nx, ny, nz};
  const double lo[3] = {xmin, ymin, zmin}, hi[3] = {xmax, ymax, zmax};
  for (int k = 0; k < 3; ++k) {
    if (n[k] < 2 || !(hi[k] > lo[k]))
      throw std::invalid_argument("KinFitFieldGrid: axis " +
                                  std::to_string(k) +
                                  " needs >= 2 points and max > min");
    d->n[k] = n[k];
    d->min[k] = lo[k];
    d->max[k] = hi[k];
    d->step[k] = (hi[k] - lo[k]) / (n[k] - 1);
  }
  const size_t size = size_t(nx) * ny * nz;
  if (bx.size() != size || by.size() != size || bz.size() != size)
    throw std::invalid_argument("KinFitFieldGrid: field arrays need nx*ny*nz = " +
                                std::to_string(size) + " values");
  d->b[0] = std::move(bx);
  d->b[1] = std::move(by);
  d->b[2] = std::move(bz);
  fData = std::move(d);
}

void KinFitFieldGrid::local(double x, double y, double z, double u[3],
                            double s[3]) const {
  u[0] = x - fCx;
  u[1] = y - fCy;
  u[2] = z - fCz;
  for (int k = 0; k < 3; ++k)
    s[k] = u[k] < 0 ? -1. : 1.;
  const int nMirror = fSymmetry == Symmetry::MirrorX    ? 1
                      : fSymmetry == Symmetry::MirrorXY ? 2
                      : fSymmetry == Symmetry::MirrorXYZ ? 3
                                                         : 0;
  for (int k = 0; k < nMirror; ++k)
    u[k] = std::abs(u[k]);
}

bool KinFitFieldGrid::isInside(double x, double y, double z) const {
  double u[3], s[3];
  local(x, y, z, u, s);
  for (int k = 0; k < 3; ++k)
    if (!(u[k] >= fData->min[k] && u[k] <= fData->max[k]))
      return false;
  return true;
}

TVector3 KinFitFieldGrid::getField(double x, double y, double z) const {
  const Data &d = *fData;
  double u[3], s[3];
  local(x, y, z, u, s);
  int i[3];
  double f[3];
  for (int k = 0; k < 3; ++k) {
    const double g = (u[k] - d.min[k]) / d.step[k];
    if (!(g >= 0. && g <= d.n[k] - 1.))
      return TVector3(0., 0., 0.); // outside the map (or NaN)
    // the last grid point belongs to the last cell
    i[k] = std::min(int(g), d.n[k] - 2);
    f[k] = g - i[k];
  }
  const size_t nyz = size_t(d.n[1]) * d.n[2], nz = d.n[2];
  const size_t i000 = i[0] * nyz + i[1] * nz + i[2];
  double B[3];
  for (int c = 0; c < 3; ++c) {
    const float *a = d.b[c].data();
    const double b00 = a[i000] + (a[i000 + nyz] - a[i000]) * f[0];
    const double b10 =
        a[i000 + nz] + (a[i000 + nyz + nz] - a[i000 + nz]) * f[0];
    const double b01 =
        a[i000 + 1] + (a[i000 + nyz + 1] - a[i000 + 1]) * f[0];
    const double b11 = a[i000 + nz + 1] +
                       (a[i000 + nyz + nz + 1] - a[i000 + nz + 1]) * f[0];
    const double b0 = b00 + (b10 - b00) * f[1];
    const double b1 = b01 + (b11 - b01) * f[1];
    B[c] = fScale * (b0 + (b1 - b0) * f[2]);
  }
  switch (fSymmetry) {
  case Symmetry::None:
    break;
  case Symmetry::MirrorX:
    B[0] *= s[0];
    break;
  case Symmetry::MirrorXY:
    B[0] *= s[0] * s[1];
    B[2] *= s[1];
    break;
  case Symmetry::MirrorXYZ:
    B[0] *= s[0] * s[1];
    B[2] *= s[1] * s[2];
    break;
  }
  return TVector3(B[0], B[1], B[2]);
}
