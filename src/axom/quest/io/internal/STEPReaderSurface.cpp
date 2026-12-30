// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/quest/io/internal/STEPReaderSurface.hpp"

namespace axom::quest::internal
{
opencascade::handle<Geom_BSplineSurface> prepareSurface(
  const opencascade::handle<Geom_BSplineSurface>& surface)
{
  if(!surface->IsUPeriodic() && !surface->IsVPeriodic())
  {
    return surface;
  }

  // Segment modifies the surface, so work on a copy. The converted shape shares the original.
  const auto clamped = opencascade::handle<Geom_BSplineSurface>::DownCast(surface->Copy());
  double u0, u1, v0, v1;
  clamped->Bounds(u0, u1, v0, v1);
  clamped->Segment(u0, u1, v0, v1, segmentTolerance(u0, u1), segmentTolerance(v0, v1));
  return clamped;
}

}  // namespace axom::quest::internal
