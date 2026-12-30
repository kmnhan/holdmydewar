//! Calculate heat loads per meter of cryostat length.
//! The dimensions and surface properties come from Parma (2014), Appendix A.
//! Positive values indicate heat flow to the colder surface.
use anyhow::Result;
use holdmydewar::Law;
use std::f64::consts::PI;

fn tube(inner: [f64; 3], outer: [f64; 3]) -> Result<f64> {
    let [d1, e1, t1] = inner;
    let [d2, e2, t2] = outer;
    let law = Law::Radiation {
        area_m2: PI * d1,
        emissivity: e1,
        other_area_m2: PI * d2,
        other_emissivity: e2,
    };
    Ok(-law.heat_flow_w(t1, t2)?)
}

fn main() -> Result<()> {
    println!("{:30} {:>14}", "Heat path", "Load (W/m)");
    let cold = [0.6, 0.12, 2.];
    let foil = [0.6, 0.06, 2.];
    let shield = [0.8, 0.1, 80.];
    let vessel = [1., 0.2, 293.];
    for (label, a, b) in [
        ("Vessel to bare cold mass", cold, vessel),
        ("Vessel to foil", foil, vessel),
        ("Shield to bare cold mass", cold, shield),
        ("Shield to foil", foil, shield),
        ("Vessel to shield", shield, vessel),
    ] {
        println!("{label:30} {:14.6}", tube(a, b)?);
    }
    let mli = Law::Mli {
        area_m2: 0.8 * PI,
        layers: 30,
        alpha_w_m2_k2: 1.401e-4,
        beta_w_m2_k4: 3.741e-9,
    };
    println!(
        "{:30} {:14.6}",
        "30 layers on shield",
        mli.heat_flow_w(293., 80.)?
    );
    for p in [1e-3, 1e-1] {
        let gas = Law::Gas {
            area_m2: PI * 0.6,
            other_area_m2: PI * 0.8,
            accommodation: 1.,
            other_accommodation: 0.4,
            pressure_pa: p,
            omega_w_m2_pa_k: 2.13,
        };
        println!(
            "{:30} {:14.6}",
            format!("Helium at {p:.3} Pa"),
            -gas.heat_flow_w(2., 80.)?
        );
    }
    Ok(())
}
