//! Reusable signed-state preparation benchmark. Each frame supplies one layer
//! of branch angles per target wire, in descending wire order.
use quantsim_core::{ry_preparation::RyPreparation, BasisIndex};
use std::{
    env,
    io::{self, BufRead, Read, Write},
    time::Instant,
};

fn main() -> io::Result<()> {
    let args: Vec<_> = env::args().collect();
    let n: usize = args[1].parse().unwrap();
    let addresses: Vec<BasisIndex> = (0..1usize << n).map(BasisIndex::from).collect();
    let mut angles = vec![0.; addresses.len() - 1];
    let rebuild = args.get(2).is_some_and(|arg| arg == "rebuild");
    let ideal = args.get(2).is_some_and(|arg| arg == "ideal");
    let mut real = vec![0.; if ideal { addresses.len() } else { 0 }];
    let mut plan = (!rebuild && !ideal).then(|| RyPreparation::new(&angles).unwrap());
    let mut frame = vec![0; angles.len() * 8];
    let mut input = io::stdin().lock();
    let mut out = io::BufWriter::new(io::stdout().lock());
    out.write_all(b"R")?;
    out.flush()?;
    while !input.fill_buf()?.is_empty() {
        input.read_exact(&mut frame)?;
        let start = Instant::now();
        for (a, bytes) in angles.iter_mut().zip(frame.chunks_exact(8)) {
            *a = f64::from_le_bytes(bytes.try_into().unwrap());
        }
        if ideal {
            let bound = Instant::now();
            RyPreparation::ideal_amplitudes_into(&angles, &mut real).unwrap();
            let elapsed = bound.elapsed().as_secs_f64();
            out.write_all(&(bound - start).as_secs_f64().to_le_bytes())?;
            out.write_all(&elapsed.to_le_bytes())?;
            for x in &real {
                out.write_all(&x.to_le_bytes())?;
                out.write_all(&0f64.to_le_bytes())?;
            }
            out.flush()?;
            continue;
        }
        if rebuild {
            drop(plan.take());
            plan = Some(RyPreparation::new(&angles).unwrap());
        } else {
            plan.as_mut().unwrap().update(&angles).unwrap();
        }
        let circuit = plan.as_ref().unwrap().circuit();
        let bound = Instant::now();
        let batch = circuit
            .amplitudes_prefix(circuit.steps.len(), &addresses)
            .unwrap();
        let elapsed = bound.elapsed().as_secs_f64();
        out.write_all(&(bound - start).as_secs_f64().to_le_bytes())?;
        out.write_all(&elapsed.to_le_bytes())?;
        for z in batch.amplitudes() {
            out.write_all(&z.re.to_le_bytes())?;
            out.write_all(&z.im.to_le_bytes())?;
        }
        out.flush()?;
    }
    Ok(())
}
