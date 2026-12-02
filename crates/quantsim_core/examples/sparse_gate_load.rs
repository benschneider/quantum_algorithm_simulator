//! Replay the conversion and first run of a dense-authored sparse custom gate.
use nalgebra::{Complex, DMatrix};
use quantsim_core::{
    circuit::{Circuit, CircuitData, RunOptions},
    core::endian_utils::to_sparse_little_endian,
};
use std::{
    error::Error,
    fs::{self, File},
    io::{BufWriter, Write},
    time::Instant,
};

type Result<T> = std::result::Result<T, Box<dyn Error>>;
type C = Complex<f32>;

struct Fixture {
    width: usize,
    dim: usize,
    row_entries: usize,
}

impl Fixture {
    fn new(width: &str, family: &str) -> Result<Self> {
        let width = width.parse::<usize>()?;
        let row_entries = match family {
            "perm" => 1,
            "mix4" => 4,
            _ => return Err("family must be perm or mix4".into()),
        };
        if !(2..=15).contains(&width) {
            return Err("expected a gate width between 2 and 15".into());
        }
        Ok(Self {
            width,
            dim: 1 << width,
            row_entries,
        })
    }

    // Independently permute the rows and columns of a block-diagonal unitary.
    // Each block is a complex phase or a phased, normalized four-point Fourier matrix.
    fn coefficient(&self, row: usize, col: usize) -> C {
        let r = (5 * row + 3) & (self.dim - 1);
        let c = (7 * col + 1) & (self.dim - 1);
        if r / self.row_entries != c / self.row_entries {
            return C::default();
        }
        let phase = (r / self.row_entries + (r % self.row_entries) * (c % self.row_entries)) % 4;
        let scale = if self.row_entries == 4 { 0.5 } else { 1.0 };
        match phase {
            0 => C::new(scale, 0.0),
            1 => C::new(0.0, scale),
            2 => C::new(-scale, 0.0),
            _ => C::new(0.0, -scale),
        }
    }

    fn write_json(&self, path: &str) -> Result<()> {
        let mut out = BufWriter::new(File::create(path)?);
        // One idle wire and cyclically permuted targets exercise the subspace path.
        let wires: Vec<_> = (0..self.width).map(|q| 1 + (q + 1) % self.width).collect();
        write!(
            out,
            "{{\"num_qubits\":{},\"steps\":[[{{\"id\":\"Custom\",\"qubits\":",
            self.width + 1
        )?;
        serde_json::to_writer(&mut out, &wires)?;
        out.write_all(b",\"matrix\":{\"BigEndian\":[")?;
        for row in 0..self.dim {
            if row > 0 {
                out.write_all(b",")?;
            }
            out.write_all(b"[")?;
            for col in 0..self.dim {
                if col > 0 {
                    out.write_all(b",")?;
                }
                let value = self.coefficient(row, col);
                if value == C::default() {
                    out.write_all(b"0")?;
                } else {
                    serde_json::to_writer(&mut out, &value)?;
                }
            }
            out.write_all(b"]")?;
        }
        out.write_all(b"]}}]],\"initial_state\":")?;
        let mut state: Vec<_> = (0..2 * self.dim)
            .map(|i| C::new((0.031 * i as f32).cos(), (0.097 * i as f32).sin()))
            .collect();
        let norm = state
            .iter()
            .map(|a| f64::from(a.norm_sqr()))
            .sum::<f64>()
            .sqrt() as f32;
        for a in &mut state {
            *a /= norm;
        }
        serde_json::to_writer(&mut out, &state)?;
        out.write_all(b"}\n")?;
        out.flush()?;
        Ok(())
    }

    fn convert(&self, path: &str) -> Result<()> {
        let dense = DMatrix::from_fn(self.dim, self.dim, |r, c| self.coefficient(r, c));
        let start = Instant::now();
        let csr = to_sparse_little_endian(&dense)?;
        let ms = start.elapsed().as_secs_f64() * 1000.0;
        assert_eq!(csr.nnz(), self.dim * self.row_entries);
        println!("convert_ms={ms:.6}\nnnz={}", csr.nnz());
        let mut out = BufWriter::new(File::create(path)?);
        for &index in csr.row_offsets().iter().chain(csr.col_indices()) {
            out.write_all(&(index as u64).to_le_bytes())?;
        }
        write_amplitudes(&mut out, csr.values())
    }
}

fn write_amplitudes(out: &mut impl Write, values: &[C]) -> Result<()> {
    for value in values {
        out.write_all(&value.re.to_le_bytes())?;
        out.write_all(&value.im.to_le_bytes())?;
    }
    out.flush()?;
    Ok(())
}

fn load(path: &str, output: Option<&str>) -> Result<()> {
    let json = fs::read_to_string(path)?;
    let start = Instant::now();
    let data: CircuitData = serde_json::from_str(&json)?;
    let mut circuit = Circuit::new(data.num_qubits);
    circuit.update_from_data(data)?;
    let decode_ms = start.elapsed().as_secs_f64() * 1000.0;
    drop(json);
    println!("decode_ms={decode_ms:.6}");
    if let Some(output) = output {
        let start = Instant::now();
        let result = circuit.run(&RunOptions::default());
        let run_ms = start.elapsed().as_secs_f64() * 1000.0;
        assert!(result.diagnostics.is_empty(), "{:?}", result.diagnostics);
        println!("run_ms={run_ms:.6}");
        write_amplitudes(
            &mut BufWriter::new(File::create(output)?),
            &result.final_state_vector.unwrap(),
        )?;
    }
    Ok(())
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [mode, input, output] if mode == "resave" || mode == "resave-sparse" => {
            let mut circuit: CircuitData = serde_json::from_reader(std::io::BufReader::new(File::open(input)?))?;
            if mode == "resave-sparse" {
                circuit.compact_custom_gate_matrices();
            }
            let mut writer = BufWriter::new(File::create(output)?);
            serde_json::to_writer(&mut writer, &circuit)?;
            writer.flush()?;
            Ok(())
        }
        [mode, path, width, family] if mode == "generate" => Fixture::new(width, family)?.write_json(path),
        [mode, width, family, path] if mode == "convert" => Fixture::new(width, family)?.convert(path),
        [mode, path, output] if mode == "load" => load(path, Some(output)),
        [mode, path] if mode == "decode" => load(path, None),
        _ => Err("usage: generate FILE WIDTH FAMILY | resave INPUT OUTPUT | resave-sparse INPUT OUTPUT | convert WIDTH FAMILY OUTPUT | load FILE OUTPUT | decode FILE".into()),
    }
}
