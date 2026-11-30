use neurogenesis_atomic_core::metabolism::{PumpPools, SodiumPotassiumPump};

fn main() -> Result<(), &'static str> {
    let initial = PumpPools {
        sodium_inside: 300,
        sodium_outside: 700,
        potassium_inside: 800,
        potassium_outside: 200,
        atp: 20,
        adp: 0,
        phosphate: 0,
        water: 1000,
        protons: 0,
    };
    let mut pump = SodiumPotassiumPump::new(initial)?;
    println!("Prescribed Na/K pump events, not enzyme kinetics:");
    println!("cycle,Na_inside,Na_outside,K_inside,K_outside,ATP,ADP,phosphate");
    for cycle in 0..=20 {
        let p = pump.pools();
        println!(
            "{cycle},{},{},{},{},{},{},{}",
            p.sodium_inside,
            p.sodium_outside,
            p.potassium_inside,
            p.potassium_outside,
            p.atp,
            p.adp,
            p.phosphate
        );
        if cycle < 20 {
            pump.cycle(1)?;
        }
    }
    if pump.cycle(1).is_ok() {
        return Err("pump should stop when ATP is depleted");
    }
    println!("Stopped: ATP depleted; no further ions transported.");
    let gradients = pump.ion_gradients(1e-18, 1e-18)?;
    println!(
        "Fixed illustrative volumes (1e-18 m3 each): E_Na={:.3} mV; E_K={:.3} mV",
        gradients[0].nernst_v(310.15)? * 1000.0,
        gradients[1].nernst_v(310.15)? * 1000.0
    );
    Ok(())
}
