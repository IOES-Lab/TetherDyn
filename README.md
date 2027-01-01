# TetherDyn

TetherDyn is a Rust library for simulating winched tethers on underwater robots.
Drive an attachment through a recorded trajectory, or use the reaction force
and moment in a closed-loop vehicle simulation. The solver reports deployed
length, tension, contact, twist and winch state at each step.

The Rust core has no third-party crate dependencies. A C interface and a
relocatable CMake package support C and C++ clients. The examples run
without Gazebo, ROS or a vehicle model.

## Start with a moving slack line

With a stable Rust toolchain installed, run the following from this checkout.

```sh
cargo test --locked --offline
cargo run --locked --offline --release --example slack -- 0.01 > soft.csv
```

Open `soft.csv` in a spreadsheet. Compare the transverse motion of the
attachment and midpoint in columns two and three. The last column gives
the mean guide tension in newtons over the final input interval of each sample.

- [Compare two bending rigidities](#compare-two-slack-lines)
- [Build and install the C interface](#install-the-c-interface)
- [Set boundary conditions and interpret forces](#choose-the-boundary-conditions)
- [Model a mooring line](#model-a-mooring-line-of-fixed-length)
- [Check warning and stop events](#check-a-warning-and-a-stop)

## Use the solver in Rust

Add a path dependency to your program's Cargo.toml. Set the path to this
directory relative to your manifest.

```toml
[dependencies]
tetherdyn = { path = "../TetherDyn" }
```

```rust
use tetherdyn::{Config, Input, System};

fn main() -> Result<(), &'static str> {
    let mut pose = Input {
        end: [4., 0., 0.],
        rotation: [1., 0., 0., 0.],
        flow: [0.; 3],
        dt: 0.002,
        retrieve: false,
    };
    let mut line = System::create(Config::default(), &pose)?;
    for i in 1..=500 {
        pose.end[0] = 4. + 0.1 * i as f64 * pose.dt;
        let step = line.advance(&pose, &[])?;
        println!("{} {} {}", step.length, step.anchor_load, line.nodes().len());
    }
    Ok(())
}
```

Run `cargo test --locked --offline` in this directory to exercise the solver.
Use `cargo doc --no-deps --offline --open` for the Rust interface.

## Compare two slack lines

Run [the slack example](examples/slack.rs) twice with different bending
rigidities EI in N m². The example moves one end of a submerged 4 m line
sideways through five cycles in 10 s. Both runs start 3 m from the guide.

```sh
cargo run --locked --offline --release --example slack -- 0.01 > soft.csv
cargo run --locked --offline --release --example slack -- 0.04 > stiff.csv
```

Plot `mid_z_m` against `time_s` to compare the vertical motion. Compare
`end_y_m` and `mid_y_m` to see how the midpoint follows the attachment.
Each file has 500 samples at 50 Hz. The solver takes four 1 ms substeps
per 4 ms input. The guide load in each row averages the last 4 ms.

The midpoint stays at node 10 because this example has 20 equal spans
and a fixed deployed length. Payout or local refinement changes that
mapping. To estimate EI, fit positions on a calibration run and compare
both positions and loads on a different run. Drag, buoyancy and the end
fitting can also affect the inferred value.

## Install the C interface

Use Cargo, CMake 3.18 or later and C and C++ compilers. From this directory,
build the static library and run the [C example](examples/tetherdyn.c).

```sh
cmake -S . -B build -DBUILD_TESTING=ON \
  -DCMAKE_INSTALL_PREFIX="$PWD/install"
cmake --build build
(cd build && ctest --output-on-failure)
cmake --install build
```

Include [tetherdyn.h](include/tetherdyn.h) and link with `libtetherdyn.a`.
For example, on macOS with the default library directory, run

```sh
cc -std=c11 -Iinstall/include examples/tetherdyn.c -Linstall/lib -ltetherdyn -lm -o example
./example
```

For a CMake project with an executable target named `vehicle`, add

```cmake
find_package(TetherDyn 1.3.0 EXACT CONFIG REQUIRED)
target_link_libraries(vehicle PRIVATE TetherDyn::TetherDyn)
```

Pass `-DCMAKE_PREFIX_PATH=/absolute/path/to/install` when configuring the
project. You can move the entire install directory and configure again.
Use a dedicated prefix if you plan to remove the library later.

Use the header from the same build as the library. Each successful
`tether_create` call gives the caller one handle. Check for a null handle,
serialize calls on each handle and call `tether_destroy` once. A nonempty
`event` ends the simulation. Later steps return that reason without advancing
the line. Create a new handle to start again. The Gazebo plugin uses the same
interface.

## Choose the boundary conditions

- Set the fixed guide position and deployed length in metres. With the default
  configuration the guide is at the origin and the line is 4 m long. Specify
  mass per length in kg/m, displaced area in m² and axial stiffness in N. If
  you change the diameter, update the displaced area for the cable you model.
- Check the initial distance from the guide to the attachment in world
  coordinates. It must be at least 0.00001 m and at most 1.01 times the
  deployed length. Include the rotated attachment offset in the calculation.
- A slack line starts on a circular arc. It bows upward when displaced water
  outweighs the cable and downward otherwise. Nearly vertical spans start
  with a lateral arc. Allow transients to decay before measuring steady loads.
- Supply the attachment position in world axes, vehicle orientation as a
  unit quaternion in wxyz order, water velocity in m/s and a positive time
  interval in seconds. The initial pose defines zero twist. Use a small enough
  interval to resolve motion and contact. The solver interpolates the position
  over substeps. It samples orientation once per call.
- Supply cylinders with unit axes, or set a static mesh with three world
  vertices per triangle. To omit cylinders in C pass NULL and a zero count.
  The mesh is copied. Node positions are borrowed and ordered from the guide
  to the vehicle. Read the count again after every step since payout, retrieval
  and local refinement can change it.
- A true retrieval flag requests winding in under the load limit. Otherwise
  the winch can hold or pay out according to the guide load. Read the mode and
  deployed length after each step. The default properties and trip limits are
  simulation settings. Choose values for the cable and winch you are modelling.

## Interpret a successful step

The returned force (N) and torque (N m) act on the vehicle in world axes.
The guide load is the mean over internal steps. The peak load is the maximum
along the line and across those steps. Read floor, hull and self-contact loads
separately. Twist (rad) accumulates rotation about the terminal tangent relative
to a frame transported along the line. Wrap (rad) describes bending around
obstacles. Neither quantity identifies a knot. The warning helper compares
absolute twist against a fraction of a positive stop limit. Check the step
result for hard stops even when the warning is clear.

## Choose the solver iterations

`iterations` sets the minimum number of passes per substep. The solver
checks the change in tension along the line and can make up to one extra
pass per span plus 64 more passes. A long, slack line can take much longer
to solve when it first tightens.

With a tension curve, the solver also checks how far each linear estimate
of strain is from the curve at the updated tension. It multiplies this gap
by the slope of the last segment because the remaining strain can cross
another knot. It uses the larger of this error in newtons and the tension
change for both checks.

Unless self-contact resolution is enabled, the solver checks for spans
that still carry zero tension after a neighboring span stretches them.
Before applying contact corrections, it estimates the load from each
such span’s extension and compliance at zero tension. On the last span
it includes the fitting compliance and damping. The damping term
accounts for line paid out when the line has only one span.
If the result exceeds the tension tolerance, the solver makes another
pass when one remains. This check alone cannot trigger `solver_error`.

If the last allowed pass still fails the convergence check and the peak
is below `max_tension`, the solver compares the remaining margin with the
largest error in newtons times the span count. If that product exceeds the
margin, the step returns `solver_error` with zero duration. Otherwise the
solver uses the last estimate, which can differ from the converged peak.

After `solver_error`, discard the loads, reduce `substep` and recreate the
line. Above `1/sqrt(3)`, `transverse_number` indicates that the time step
is too large. The solver may return `solver_error` or an inaccurate peak
tension. Even below that threshold, halve `substep` and repeat the same
motion until the peak changes little. Check sensitivity to `spacing` near
a tension limit.

## Model a line that crosses the water surface

The solver assumes full immersion unless you specify a flat water surface.
After creating the line, call `line.set_water_level(z)` in Rust or
`tether_set_water_level(line, z)` in C. In Gazebo set `<water_level>` in the
plugin configuration. Use the world height in metres. A nonfinite height
leaves the previous setting in place and returns false from the setter.

Each substep starts by integrating the wet portion of each straight span
with linear nodal weights. A horizontal span exactly on the surface counts
as half wet. Only the wet fraction contributes buoyancy, drag and added
mass. The whole cable retains its weight and structural mass. The initial
arc still uses fully submerged properties. Allow time for it to adjust.
This approximation omits waves, air drag and water-entry impulses.
The force at the attachment includes the reaction from the last bend.

## Model a mooring line of fixed length

The defaults describe a light winched tether. For a mooring line set
`initial_length` equal to `max_length` and leave the retrieval flag false.
Raise `max_tension` above the largest load you expect and set `end_stiffness`
for the end fitting. For a line in air set `density` to the density of air.

Without a table, the solver uses a constant axial stiffness `ea`.
A table describes only the rope's nonlinear elastic response. Use a curve
measured by pulling the rope slowly in one direction. The end fitting has
its own stiffness.

After creating the line, call `line.set_tension_curve(&points)` in Rust or
`tether_set_tension_curve(line, strain, tension, count)` in C.
Strain is the extension of the rope divided by its unloaded length.
Tension is in newtons. Both must be positive and rise strictly.
Starting at the implied origin, strain increments must be at least 1e-6.
Each slope (change in tension divided by change in strain) must be between
1 and 1e12 N inclusive. The last slope divided by the first must not exceed
1000. In double precision, each slope must be at least (1 − 1e-9) times
the previous slope to allow for rounding.

The last slope continues beyond the table. The solver rejects a curve if
the rope softens over part of the strain range, apart from the rounding
tolerance above. If the table is invalid, the setter returns `false` and
leaves the previous setting in place.

Loading and unloading follow the same curve. The model omits hysteresis,
permanent stretch, and creep. It does not adjust stiffness for loading
rate, mean tension, or load amplitude.

Under repeated loads such as waves, a quasi-static curve can underestimate
tension fluctuations. For cyclic loads, use stiffness measured under the
same loading conditions.

We tested the curve model only with synthetic data. We have not compared
its predictions with rope experiments.

A taut line limits the substep. After each step read
`line.transverse_number()` in Rust or `tether_transverse_number(line)` in C.
For each internal node, use the larger adjacent tension `T`, the shorter
adjacent rest length `h` and the effective node mass `M`, including added
mass. The diagnostic is the maximum of `dt * sqrt(T / (M * h))` over those
nodes and all substeps of duration `dt`. It is zero without internal nodes.
On a uniform grid this reduces to `(dt / h) * sqrt(T / m)`, where `m` is
the effective mass per unit length.

Values above `1/sqrt(3)` (about 0.577) indicate a risk of alternating
transverse motion. The diagnostic alone does not stop the simulation.
Reduce `substep` or increase `spacing` to lower it.

## Check a warning and a stop

Run `./build/tether_example` after the standalone build. The first exercise
pulls the attachment 0.1 m and checks that the winch pays out. The second
rotates the attachment about a straight, single-span line. The warning
starts at 0.8 rad and the stop limit is 1 rad. Expect these samples.

```text
17 nodes, 4.099 m deployed, 6.269 N at guide, twist warning 0
0.75 rad, warning 0, event none
0.85 rad, warning 1, event none
1.05 rad, warning 1, event twist
```

The example exits successfully only if both exercises pass, including
a check that the first stop stays latched. These angles exercise the
interface. Select limits independently for your own simulation.

## Read the final load record

Rust returns an error on a stop. In C check `event` and
`tether_last_duration(line)`. The latter gives the interval in seconds
covered by the load averages. Gazebo records it as `load_duration_s`.
The log timestamp is the simulator update time. The logged position is
the last computed attachment position. Gazebo never applies a stopped
step's wrench to the vehicle.

A positive interval includes the internal step that tripped the limit.
Force, guide tension and contact loads are means over that interval.
Peak, strain, contact count and wrap are maxima and gap is the minimum.
Only a successful step or a twist trip has a new twist, warning state
and torsional moment. An earlier trip reports only the mean hull moment
in the torque field. With a zero interval, use only the stop reason.
This covers rejected input, an interrupted mesh solve and calls after
a stop. Destroy the handle before starting a new run.

## Scope and POSIM integration

The examples illustrate simulation behaviour. Calibrate the line and winch
for the installation you study, and check convergence in space and time.
A twist warning alone cannot establish clearance or diagnose entanglement.

TetherDyn is a standalone Rust library. The Cargo package `tetherdyn` builds
without ROS or Gazebo.

POSIM's [`posim_gz_tether`](https://github.com/IOES-Lab/POSIM/tree/17b40403add98715110487ad4597e9e08bc364f2/gazebo/posim_gz_tether)
package is an example of a downstream ROS 2 application for Gazebo.
Its Gazebo plugin calls the TetherDyn C API.

At the linked revision, POSIM pins TetherDyn as a Git submodule at
`gazebo/posim_gz_tether/tetherdyn`.

Pin the TetherDyn commit and report its hash with your results.

## License

[Apache License 2.0](LICENSE). The original POSIM copyright notices
are retained in the source files.
