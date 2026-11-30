//! Nonrelativistic electrostatic point particles in SI units. Not an atomic binding model.
use crate::{
    constants::{COULOMB_K, LIGHT_SPEED},
    particle::Particle,
};
pub type Vec3 = [f64; 3];
fn add(a: Vec3, b: Vec3) -> Vec3 {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: Vec3, b: Vec3) -> Vec3 {
    std::array::from_fn(|i| a[i] - b[i])
}
fn scale(a: Vec3, s: f64) -> Vec3 {
    a.map(|x| x * s)
}
fn dot(a: Vec3, b: Vec3) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
fn finite(a: Vec3) -> bool {
    a.iter().all(|x| x.is_finite())
}
#[derive(Debug, Clone, Copy)]
pub struct Body {
    pub kind: Particle,
    pub position_m: Vec3,
    pub velocity_m_s: Vec3,
}
impl Body {
    pub fn new(kind: Particle, position_m: Vec3, velocity_m_s: Vec3) -> Result<Self, &'static str> {
        let b = Self {
            kind,
            position_m,
            velocity_m_s,
        };
        b.validate()?;
        Ok(b)
    }
    fn validate(&self) -> Result<(), &'static str> {
        if !finite(self.position_m)
            || !finite(self.velocity_m_s)
            || dot(self.velocity_m_s, self.velocity_m_s).sqrt() >= 0.01 * LIGHT_SPEED
        {
            return Err("invalid state or speed outside nonrelativistic domain");
        }
        Ok(())
    }
}
/// Force on a from b. Reject close encounters instead of inventing a binding law.
pub fn pair(a: &Body, b: &Body, min_distance_m: f64) -> Result<(Vec3, f64), &'static str> {
    a.validate()?;
    b.validate()?;
    if !min_distance_m.is_finite() || min_distance_m <= 0.0 {
        return Err("invalid distance cutoff");
    }
    let d = sub(a.position_m, b.position_m);
    let r = dot(d, d).sqrt();
    let q = a.kind.charge_c() * b.kind.charge_c();
    if q == 0.0 {
        return Ok(([0.0; 3], 0.0));
    }
    if !r.is_finite() || r < min_distance_m {
        return Err("close encounter outside model domain");
    }
    let u = COULOMB_K * q / r;
    let f = scale(d, u / (r * r));
    if !u.is_finite() || !finite(f) {
        return Err("nonfinite interaction");
    }
    Ok((f, u))
}
#[derive(Debug, Clone)]
pub struct World {
    bodies: Vec<Body>,
    time_s: f64,
    min_distance_m: f64,
}
impl World {
    pub fn new(bodies: Vec<Body>, min_distance_m: f64) -> Result<Self, &'static str> {
        if !min_distance_m.is_finite() || min_distance_m <= 0.0 {
            return Err("invalid distance cutoff");
        }
        for b in &bodies {
            b.validate()?;
        }
        let w = Self {
            bodies,
            time_s: 0.0,
            min_distance_m,
        };
        w.forces()?;
        Ok(w)
    }
    pub fn bodies(&self) -> &[Body] {
        &self.bodies
    }
    pub fn time_s(&self) -> f64 {
        self.time_s
    }
    pub fn forces(&self) -> Result<(Vec<Vec3>, f64), &'static str> {
        let mut f = vec![[0.0; 3]; self.bodies.len()];
        let mut u = 0.0;
        for i in 0..self.bodies.len() {
            for j in i + 1..self.bodies.len() {
                let (p, v) = pair(&self.bodies[i], &self.bodies[j], self.min_distance_m)?;
                f[i] = add(f[i], p);
                f[j] = sub(f[j], p);
                u += v;
            }
        }
        if !u.is_finite() || !f.iter().all(|x| finite(*x)) {
            return Err("nonfinite aggregate");
        }
        Ok((f, u))
    }
    pub fn energy_j(&self) -> Result<f64, &'static str> {
        let (_, u) = self.forces()?;
        Ok(u + self
            .bodies
            .iter()
            .map(|b| 0.5 * b.kind.mass_kg() * dot(b.velocity_m_s, b.velocity_m_s))
            .sum::<f64>())
    }
    pub fn momentum(&self) -> Vec3 {
        self.bodies.iter().fold([0.0; 3], |p, b| {
            add(p, scale(b.velocity_m_s, b.kind.mass_kg()))
        })
    }
    /// Velocity Verlet. All updates are transactional on failure.
    pub fn step(&mut self, dt_s: f64) -> Result<(), &'static str> {
        if !dt_s.is_finite()
            || dt_s <= 0.0
            || !(self.time_s + dt_s).is_finite()
            || self.time_s + dt_s <= self.time_s
        {
            return Err("invalid timestep");
        }
        let (f0, _) = self.forces()?;
        let mut next = self.clone();
        for (b, f) in next.bodies.iter_mut().zip(f0) {
            b.velocity_m_s = add(b.velocity_m_s, scale(f, 0.5 * dt_s / b.kind.mass_kg()));
            b.position_m = add(b.position_m, scale(b.velocity_m_s, dt_s));
            b.validate()?;
        }
        let (f1, _) = next.forces()?;
        for (b, f) in next.bodies.iter_mut().zip(f1) {
            b.velocity_m_s = add(b.velocity_m_s, scale(f, 0.5 * dt_s / b.kind.mass_kg()));
            b.validate()?;
        }
        next.time_s += dt_s;
        *self = next;
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn body(k: Particle, x: f64) -> Body {
        Body::new(k, [x, 0., 0.], [0.; 3]).unwrap()
    }
    #[test]
    fn forces_sign_and_symmetry() {
        let p = body(Particle::Proton, 0.);
        let e = body(Particle::Electron, 1e-9);
        let (f, u) = pair(&p, &e, 1e-12).unwrap();
        assert!(f[0] > 0. && u < 0.);
        assert_eq!(pair(&e, &p, 1e-12).unwrap().0[0], -f[0]);
        assert!(pair(&p, &body(Particle::Proton, 1e-9), 1e-12).unwrap().0[0] < 0.);
        assert_eq!(
            pair(&p, &body(Particle::Neutron, 1e-9), 1e-12).unwrap().0,
            [0.; 3]
        );
    }
    #[test]
    fn dynamics_conserve() {
        let mut w = World::new(
            vec![body(Particle::Proton, 0.), body(Particle::Proton, 1e-9)],
            1e-12,
        )
        .unwrap();
        let e = w.energy_j().unwrap();
        for _ in 0..1000 {
            w.step(1e-17).unwrap();
        }
        assert!(w.bodies()[0].position_m[0] < 0.);
        assert!((w.energy_j().unwrap() / e - 1.).abs() < 1e-6);
        assert!(w.momentum()[0].abs() < 1e-35);
    }
    #[test]
    fn invalid_step_transaction() {
        let mut w = World::new(vec![body(Particle::Proton, 0.)], 1e-12).unwrap();
        assert!(w.step(-1.).is_err());
        assert_eq!(w.time_s(), 0.);
    }
    #[test]
    fn rejects_singularity() {
        assert!(pair(
            &body(Particle::Proton, 0.),
            &body(Particle::Electron, 0.),
            1e-12
        )
        .is_err());
    }
}
