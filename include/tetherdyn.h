// Copyright 2026 POSIM contributors
// SPDX-License-Identifier: Apache-2.0

#ifndef TETHERDYN_H
#define TETHERDYN_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
#include <array>
using TetherVec = std::array<double, 3>;
using TetherQuat = std::array<double, 4>;
extern "C"
{
#else
typedef double TetherVec[3];
typedef double TetherQuat[4];
#endif

  // All quantities use SI units. Positions, velocities and loads use world axes.
  typedef struct TetherConfig
  {
    TetherVec anchor;
    double initial_length, min_length, max_length;
    double payout_on, payout_off, payout_speed, reel_mass, retrieve_speed, retrieve_limit;
    double spacing, substep, diameter, mass_per_m, displaced_area, density;
    double cd_normal, cd_tangent, added_mass, ea, end_stiffness, end_damping, ei, gj;
    double friction, max_tension, max_twist, max_wrap;
    uint32_t iterations;
    double floorZ;
    bool resolveSelfContact;
    TetherVec hullSize, hullOffset;
  } TetherConfig;

  typedef struct TetherCylinder
  {
    TetherVec center, axis;
    double radius, halfHeight;
  } TetherCylinder;

  typedef struct TetherInput
  {
    TetherVec end;
    TetherQuat rotation;
    TetherVec flow;
    double dt;
    bool retrieve;
  } TetherInput;

  typedef struct TetherOutput
  {
    TetherVec force, torque;
    double length, anchorLoad, payoutTrigger, peak, strain, twist, wrap, gap;
    size_t contacts;
    char mode[12], event[24];
    double floorLoad, floorDrag, selfLoad, hullLoad;
  } TetherOutput;
  typedef struct TetherTwistStatus
  {
    double ratio;
    bool warning;
  } TetherTwistStatus;

  typedef struct TetherCable TetherCable;
  TetherConfig tether_default_config(void);

  // The initial pose sets the twist reference. Use unit quaternions in wxyz order.
  // A null return indicates invalid configuration or initialization failure.
  TetherCable * tether_create(TetherConfig config, TetherInput initial);

  // Optional flat water surface in world metres. Returns false for a nonfinite height.
  bool tether_set_water_level(TetherCable * cable, double z);

  // Replace constant ea by count (strain, tension) points for a line of fixed length.
  // Loading and unloading follow the same elastic curve. For cyclic loads,
  // use stiffness measured under the same loading conditions.
  // Both arrays must rise strictly. From the implied origin, strain increments
  // must be >= 1e-6 and slopes must be in [1, 1e12] N. Last/first slope <= 1000.
  // In double precision each slope must be >= (1 - 1e-9) times the previous slope.
  // The last slope continues past the table.
  // Set initial_length equal to max_length. Keep retrieve false to maintain fixed length.
  // Returns false and changes nothing if invalid.
  bool tether_set_tension_curve(
    TetherCable * cable, const double * strain, const double * tension, size_t count);

  // Maximum dt * sqrt(T / (M * h)) over internal nodes and substeps, or zero
  // without internal nodes. T is the larger adjacent tension, h the shorter
  // adjacent rest length and M the effective node mass including added mass.
  // Above 1/sqrt(3), alternating transverse motion is possible. No trip is issued.
  double tether_transverse_number(const TetherCable * cable);

  // Seconds covered by load means on this call. Zero invalidates the loads.
  double tether_last_duration(const TetherCable * cable);

  // The solver copies the triangle vertices. Invalid meshes leave the previous mesh intact.
  bool tether_set_mesh(TetherCable * cable, const TetherVec * vertices, size_t count);

  // Supply a unit axis for each cylinder. Pass NULL for zero cylinders.
  // A nonempty event string terminates the run. Discard the cable after a trip.
  void tether_step(
    TetherCable * cable, const TetherInput * input, const TetherCylinder * posts, size_t count,
    TetherOutput * output);

  // Borrowed until the next step or destruction. Read the count on every call.
  const TetherVec * tether_nodes(const TetherCable * cable, size_t * count);
  TetherTwistStatus tether_twist_status(double twist, double limit, double warningRatio);

  // Serialize access per cable and destroy each successful allocation once.
  void tether_destroy(TetherCable * cable);

#ifdef __cplusplus
}
#endif
#endif
