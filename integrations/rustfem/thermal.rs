//! Compile this module in the host that depends on both rust_fem and rustmath_universal.
use rust_fem::{
    mesh::Mesh,
    thermal::{ThermalMaterial, ThermalProblem, solve_steady},
};
use rustmath_universal::pde::{HeatBox, HeatSolution, Volume};
pub fn solve(problem: &HeatBox) -> Result<HeatSolution, String> {
    problem.validate()?;
    let [nx, ny, nz] = problem.cells;
    let [x, y, z] = problem.length;
    let mut mesh = match problem.element {
        Volume::Hex8 => Mesh::box_mesh(x, y, z, nx, ny, nz),
        Volume::Tet4 | Volume::Tet10 => Mesh::box_tet4_mesh(x, y, z, nx, ny, nz),
    }
    .map_err(|e| e.to_string())?;
    // RustFEM centers its x and y coordinates. HeatBox starts at the origin.
    for p in &mut mesh.nodes {
        p[0] += x / 2.;
        p[1] += y / 2.;
    }
    let mesh = if problem.element == Volume::Tet10 {
        mesh.to_tet10().map_err(|e| e.to_string())?
    } else {
        mesh
    };
    let mut heat = ThermalProblem::new(ThermalMaterial::isotropic(problem.k, 1., 1.));
    heat.volumetric_source = problem.source;
    for (i, p) in mesh.nodes.iter().enumerate() {
        if p[0].abs() <= x * 1e-12 {
            heat.fix_nodes(&[i], problem.ends[0])
        } else if (p[0] - x).abs() <= x * 1e-12 {
            heat.fix_nodes(&[i], problem.ends[1])
        }
    }
    let r = solve_steady(&mesh, &heat, &Default::default()).map_err(|e| e.to_string())?;
    problem.check(mesh.nodes, r.temperature, r.element_flux)
}
#[test]
fn wall() {
    for element in [Volume::Hex8, Volume::Tet4, Volume::Tet10] {
        let p = HeatBox {
            element,
            cells: [3, 2, 2],
            length: [1.; 3],
            k: 2.,
            source: 0.,
            ends: [1., 3.],
        };
        let r = solve(&p).unwrap();
        assert!(r.max_error < 1e-6, "{:?}: {}", element, r.max_error);
        assert!(r.flux.iter().all(|f| (f[0] + 4.).abs() < 1e-5))
    }
}
