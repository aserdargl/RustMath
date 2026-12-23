use rustmath_core::solvers::*;

#[test]
fn quartic_solution_and_direction() {
    // y'=4t³ integrates to t⁴. The dense polynomial reproduces this exactly.
    for direction in [EventDirection::Rising, EventDirection::Falling] {
        let (_, events) = solve_ode_rk45_with_directed_events(
            |t, _| vec![4. * t.powi(3)],
            |_, y| y[0] - 0.0625,
            direction,
            0.,
            1.,
            &[0.],
            1e-5,
            1e-7,
            100,
        )
        .unwrap();
        if direction == EventDirection::Falling {
            assert!(events.is_empty());
        } else {
            assert_eq!(events.len(), 1);
            assert!((events[0].t - 0.5).abs() < 1e-13);
        }
    }
}
#[test]
fn shared_step_endpoint_occurs_once() {
    let (_, events) = solve_ode_rk45_with_events(
        |_, _| vec![0.],
        |t, _| t - 0.02,
        0.,
        1.,
        &[0.],
        1e-5,
        1e-7,
        100,
    )
    .unwrap();
    assert_eq!(events.len(), 1);
    assert_eq!(events[0].t, 0.02);
}
