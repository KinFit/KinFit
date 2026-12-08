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
 * KinFitFieldGrid.h
 *
 * Field map on a regular 3D grid (e.g. a dipole map from a magnet
 * calculation), trilinear interpolation, zero outside the grid.
 *
 * Grid: n points per axis from min to max (both included) in the local
 * frame, local = global - centre [mm]; values B [T], stored with the z index
 * running fastest: index = (ix * ny + iy) * nz + iz.
 *
 * Mirror symmetries (map stored for one half / quadrant / octant only), for
 * a dipole with its main component By, symmetric about the planes through
 * the centre:
 *   MirrorX:   x -> |x|;          Bx *= sx
 *   MirrorXY:  x, y -> |x|, |y|;  Bx *= sx sy, Bz *= sy
 *   MirrorXYZ: x, y, z -> |.|;    Bx *= sx sy, Bz *= sy sz
 * (s = sign of the local coordinate). By is unchanged in all cases.
 *
 * The grid data are shared between copies (clone() is cheap: KinFitter
 * copies the field it is given).
 */

#pragma once

#include "KinFitField.h"

#include <memory>
#include <vector>

class KinFitFieldGrid : public KinFitField {
public:
  enum class Symmetry { None, MirrorX, MirrorXY, MirrorXYZ };

  /** @param nx,xmin,xmax ... grid points and range per axis [mm], local
   *  @param bx,by,bz field values [T], nx*ny*nz each (z index fastest)
   *  @param symmetry stored part of the map, see above
   *  @param centre position of the local origin [mm]
   *  @param scale factor for all field values (e.g. magnet current) */
  KinFitFieldGrid(int nx, double xmin, double xmax, int ny, double ymin,
                  double ymax, int nz, double zmin, double zmax,
                  std::vector<float> bx, std::vector<float> by,
                  std::vector<float> bz, Symmetry symmetry = Symmetry::None,
                  const TVector3 &centre = TVector3(), double scale = 1.);

  TVector3 getField(double x, double y, double z) const override;
  using KinFitField::getField;
  KinFitField *clone() const override { return new KinFitFieldGrid(*this); }

  /** @brief Same map with another scale factor. */
  void setScale(double scale) { fScale = scale; }
  double getScale() const { return fScale; }
  Symmetry getSymmetry() const { return fSymmetry; }
  TVector3 getCentre() const { return TVector3(fCx, fCy, fCz); }
  /** @brief True if the point [mm] lies inside the map (after mirroring). */
  bool isInside(double x, double y, double z) const;

private:
  struct Data {
    int n[3];
    double min[3], max[3], step[3];
    std::vector<float> b[3];
  };
  std::shared_ptr<const Data> fData;
  Symmetry fSymmetry = Symmetry::None;
  double fCx = 0, fCy = 0, fCz = 0;
  double fScale = 1.;

  /** Local, mirrored coordinates and the sign of each local coordinate. */
  void local(double x, double y, double z, double u[3], double s[3]) const;
};
