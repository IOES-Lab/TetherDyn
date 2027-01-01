// SPDX-License-Identifier: Apache-2.0

use tetherdyn::{Config, Input, Output, System};

fn pull(rise: f64, floor_z: f64) -> Result<Output, &'static str> {
    let config = Config {
        initial_length: 2.0,
        max_length: 2.0,
        spacing: 1.0,
        substep: 0.01,
        mass_per_m: 0.1,
        density: 1000.0,
        displaced_area: 0.00005,
        ea: 10_000.0,
        end_stiffness: 10_000.0,
        end_damping: 0.0,
        added_mass: 0.0,
        ei: 0.0,
        iterations: 1,
        max_tension: 10.0,
        floor_z,
        ..Config::default()
    };
    let mut input = Input {
        end: [0.0, 0.0, 2.0],
        rotation: [1.0, 0.0, 0.0, 0.0],
        flow: [0.0; 3],
        dt: config.substep,
        retrieve: false,
    };
    let mut line = System::create(config, &input).unwrap();
    input.end[2] += rise;
    line.advance(&input, &[])
}

#[test]
fn first_pull_trips_the_tension_limit() {
    // Two 1 m spans. The end spring halves the upper stiffness to 5000 N/m.
    // The 0.1 kg midpoint weighs 0.4905 N in water. Its upward displacement
    // u in metres satisfies (0.1 / 0.01²) u = 5000 (0.004 - u) - 10000 u - 0.4905.
    // Both spans stretch. The upper tension is 13.90328125 N, over 3.9 N above the limit.
    assert_eq!(pull(0.004, f64::NEG_INFINITY).map(|out| out.peak), Err("tension"));
}

#[test]
fn smaller_pull_with_a_floor_completes_without_contact() {
    let out = pull(0.001, -1.0).unwrap();
    assert!(out.peak > 0.0);
    assert_eq!(out.floor_load, 0.0);
}
