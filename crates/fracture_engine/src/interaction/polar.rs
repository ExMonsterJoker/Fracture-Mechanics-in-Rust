//! Closest-point polar coordinates `(r, theta)` on straight and curved crack fronts (`dielem_b.f`).

use crate::frame::curvature::CurvatureFit;
use crate::{FractureError, Result};

/// Local polar coordinates `(r, theta)` relative to the closest point on the crack front.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolarPoint {
    pub r: f64,
    pub theta: f64,
    pub x_signed: f64,
    pub y_local: f64,
    pub phi: f64,
}

/// Project `point_local` orthogonally onto the crack front described by `curvature`
/// and `front_local_segments` to compute `(r, theta)`.
pub fn polar_coords(
    point_local: [f64; 3],
    curvature: &CurvatureFit,
    front_local_segments: &[([f64; 3], [f64; 3])],
) -> Result<PolarPoint> {
    let [px, py, pz] = point_local;
    let y_local = py;

    let (x_signed, phi) = match *curvature {
        CurvatureFit::Straight => {
            if front_local_segments.is_empty() {
                (px, 0.0)
            } else {
                let mut best_seg = front_local_segments[0];
                let mut best_dist_sq = f64::INFINITY;
                for &(p0, p1) in front_local_segments {
                    let mx = 0.5 * (p0[0] + p1[0]);
                    let mz = 0.5 * (p0[2] + p1[2]);
                    let d_sq = (px - mx).powi(2) + (pz - mz).powi(2);
                    if d_sq < best_dist_sq {
                        best_dist_sq = d_sq;
                        best_seg = (p0, p1);
                    }
                }
                let (p0, p1) = if best_seg.1[2] >= best_seg.0[2] {
                    best_seg
                } else {
                    (best_seg.1, best_seg.0)
                };
                let dx = p1[0] - p0[0];
                let dz = p1[2] - p0[2];
                let len = dx.hypot(dz);
                if len <= 1.0e-15 {
                    (px, 0.0)
                } else {
                    let x_s = ((px - p0[0]) * dz - (pz - p0[2]) * dx) / len;
                    let phi = (-dx).atan2(dz);
                    (x_s, phi)
                }
            }
        }
        CurvatureFit::Circle {
            center_xz: [x_c, z_c],
            radius,
            ..
        } => {
            let d1 = px - x_c;
            let d2 = pz - z_c;
            let dist = d1.hypot(d2);
            if x_c <= 0.0 {
                (dist - radius, d2.atan2(d1))
            } else {
                (radius - dist, (-d2).atan2(-d1))
            }
        }
        CurvatureFit::QuadraticPoly {
            coeffs: [a, b, c], ..
        } => newton_poly_projection(px, pz, |z| {
            let g = (a * z + b) * z + c;
            let gp = 2.0 * a * z + b;
            let gpp = 2.0 * a;
            (g, gp, gpp)
        }),
        CurvatureFit::QuarticPoly {
            coeffs: [a, b, c, d, e],
            ..
        } => newton_poly_projection(px, pz, |z| {
            let g = (((a * z + b) * z + c) * z + d) * z + e;
            let gp = ((4.0 * a * z + 3.0 * b) * z + 2.0 * c) * z + d;
            let gpp = (12.0 * a * z + 6.0 * b) * z + 2.0 * c;
            (g, gp, gpp)
        }),
    };

    let r = x_signed.hypot(y_local);
    if !r.is_finite() || r <= 1.0e-15 {
        return Err(FractureError::DegenerateFront(format!(
            "singular polar radius r={r:.3e} at local point [{px:.3e}, {py:.3e}, {pz:.3e}]"
        )));
    }
    let theta = y_local.atan2(x_signed);

    Ok(PolarPoint {
        r,
        theta,
        x_signed,
        y_local,
        phi,
    })
}

fn newton_poly_projection(
    px: f64,
    pz: f64,
    eval: impl Fn(f64) -> (f64, f64, f64),
) -> (f64, f64) {
    let mut z = pz;
    for _ in 0..15 {
        let (g, gp, gpp) = eval(z);
        let f = (z - pz) + (g - px) * gp;
        let fp = 1.0 + gp * gp + (g - px) * gpp;
        if fp.abs() <= 1.0e-20 {
            break;
        }
        let dz = f / fp;
        z -= dz;
        if dz.abs() <= 1.0e-13 * (1.0 + z.abs()) {
            break;
        }
    }
    let (x_star, gp, _) = eval(z);
    let base = (px - x_star).hypot(pz - z);
    let x_signed = if px >= x_star { base } else { -base };
    let phi = (-gp).atan();
    (x_signed, phi)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn polar_coords_straight_circle_and_polynomials() -> Result<()> {
        // Straight front along Z: all 4 quadrants
        for (px, py, exp_r, exp_theta) in [
            (3.0, 4.0, 5.0, (4.0_f64).atan2(3.0)),
            (-3.0, 4.0, 5.0, (4.0_f64).atan2(-3.0)),
            (-3.0, -4.0, 5.0, (-4.0_f64).atan2(-3.0)),
            (3.0, -4.0, 5.0, (-4.0_f64).atan2(3.0)),
        ] {
            let p = polar_coords([px, py, 1.0], &CurvatureFit::Straight, &[])?;
            assert!((p.r - exp_r).abs() < 1e-13);
            assert!((p.theta - exp_theta).abs() < 1e-13);
        }

        // Convex circle R = 100 centered at (-100, 0)
        let r_curv = 100.0_f64;
        let circle_convex = CurvatureFit::Circle {
            center_xz: [-r_curv, 0.0],
            radius: r_curv,
            kappa: 1.0 / r_curv,
        };
        let phi = 0.05_f64;
        let r_pt = 0.2_f64;
        let theta_pt = 0.6 * PI;
        let x_s = r_pt * theta_pt.cos();
        let y_l = r_pt * theta_pt.sin();
        let rad = r_curv + x_s;
        let pt = [rad * phi.cos() - r_curv, y_l, rad * phi.sin()];
        let p = polar_coords(pt, &circle_convex, &[])?;
        assert!((p.r - r_pt).abs() < 1e-12);
        assert!((p.theta - theta_pt).abs() < 1e-12);

        // Concave circle R = 100 centered at (+100, 0)
        let circle_concave = CurvatureFit::Circle {
            center_xz: [r_curv, 0.0],
            radius: r_curv,
            kappa: -1.0 / r_curv,
        };
        let rad_c = r_curv - x_s;
        let pt_c = [r_curv - rad_c * phi.cos(), y_l, rad_c * phi.sin()];
        let pc = polar_coords(pt_c, &circle_concave, &[])?;
        assert!((pc.r - r_pt).abs() < 1e-12);
        assert!((pc.theta - theta_pt).abs() < 1e-12);

        // Quadratic parabola x = -0.01 * z^2
        let quad = CurvatureFit::QuadraticPoly {
            coeffs: [-0.01, 0.0, 0.0],
            kappa: 0.02,
        };
        let pq = polar_coords([0.5, 0.5, 0.0], &quad, &[])?;
        assert!((pq.r - (0.5_f64).hypot(0.5)).abs() < 1e-12);
        assert!((pq.theta - 0.25 * PI).abs() < 1e-12);

        // Quartic polynomial x = -0.005 * z^2
        let quart = CurvatureFit::QuarticPoly {
            coeffs: [0.0, 0.0, -0.005, 0.0, 0.0],
            kappa: 0.01,
        };
        let pq4 = polar_coords([-0.3, -0.4, 0.0], &quart, &[])?;
        assert!((pq4.r - 0.5).abs() < 1e-12);
        assert!((pq4.theta - (-0.4_f64).atan2(-0.3)).abs() < 1e-12);

        Ok(())
    }
}
