//! Matched sparse address batches; one mode per fresh release test process.
use super::{native_query_bench::ring, network, sliced, try_batch};
use crate::BasisIndex;
use std::{collections::BTreeMap, time::Instant};

#[test]
#[ignore = "bounded sparse amplitude benchmark"]
fn sparse_address_batch() {
    let case = std::env::var("QUANTSIM_QUERY_CASE").unwrap();
    let pattern = std::env::var("QUANTSIM_QUERY_PATTERN").unwrap();
    let mode = std::env::var("QUANTSIM_OUTPUT_MODE").unwrap();
    let (c, depth) = if case == "ring" {
        (ring(18), 8)
    } else {
        let depth = case.strip_prefix("sycamore").unwrap().parse().unwrap();
        (
            crate::circuits::load_template("sycamore_sampling_53").unwrap(),
            depth,
        )
    };
    let mask = (1u128 << c.num_qubits) - 1;
    let queries = match pattern.as_str() {
        "clusters" => vec![mask, 0, mask ^ 1, 1, 0],
        "reversed" => {
            let top = 1u128 << (c.num_qubits - 1);
            vec![mask, 0, mask ^ top, top, 0]
        }
        "scattered" => vec![
            0,
            mask & 0x15555555555555,
            mask & 0x0ccccccccccccc,
            mask & 0x123456789abcde,
        ],
        "scattered8" => [
            0,
            0x15555555555555,
            0x0ccccccccccccc,
            0x123456789abcde,
            0x16ce219d37ba48,
            0x0a84ed39c2b71f,
            0x1c379a26d0854b,
            0x075db0ac4e6139,
        ]
        .map(|word| mask & word)
        .to_vec(),
        _ => panic!("unknown output pattern"),
    };

    let begin = Instant::now();
    let mut method = None;
    let values = match mode.as_str() {
        "bounded" => try_batch(&c, depth, &queries),
        "sliced" => sliced::try_value(network::compile(&c, depth).unwrap(), &queries, 20e9, 0.),
        "public" => {
            let words = queries
                .iter()
                .copied()
                .map(BasisIndex::from)
                .collect::<Vec<_>>();
            let batch = c.amplitudes_prefix(depth, &words).unwrap();
            method = Some(format!("{:?}", batch.method()));
            Some(batch.amplitudes().to_vec())
        }
        "fixed" => {
            let mut saved = BTreeMap::new();
            queries
                .iter()
                .map(|q| {
                    if let Some(&value) = saved.get(q) {
                        return Some(value);
                    }
                    let value = *try_batch(&c, depth, &[*q])?.first()?;
                    saved.insert(*q, value);
                    Some(value)
                })
                .collect()
        }
        _ => panic!("unknown probe mode"),
    };
    let seconds = begin.elapsed().as_secs_f64();
    let amplitudes = values.map(|v| v.iter().map(|z| [z.re, z.im]).collect::<Vec<_>>());
    eprintln!(
        "SPARSE_RESULT {}",
        serde_json::json!({
            "case":case,"pattern":pattern,"mode":mode,"method":method,"words":queries,"seconds":seconds,"values":amplitudes,
        })
    );
}
