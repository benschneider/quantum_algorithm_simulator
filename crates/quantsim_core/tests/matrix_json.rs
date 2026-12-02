use nalgebra::{Complex, DMatrix};
use quantsim_core::types::GateMatrix;
use serde_json::{json, Value};

fn decode(payload: &str) -> serde_json::Result<DMatrix<Complex<f32>>> {
    let json = format!(r#"{{"BigEndian":{payload}}}"#);
    match serde_json::from_str(&json)? {
        GateMatrix::BigEndian(m) => Ok(m),
        GateMatrix::LittleEndian(_) => unreachable!(),
    }
}

#[test]
fn row_and_saved_layouts_preserve_every_coordinate() {
    for (height, width) in [(1, 1), (1, 5), (5, 1), (3, 2), (2, 3), (65, 65), (33, 67)] {
        let expected = DMatrix::from_fn(height, width, |r, c| {
            let re = (r * width + c) as f32;
            let im = if r > 0 && c % 2 == 0 { 0.0 } else { -re - 0.5 };
            Complex::new(re, im)
        });
        // The first row looks like the flat complex-value list in a saved matrix.
        let rows: Vec<Vec<Value>> = (0..height)
            .map(|r| {
                (0..width)
                    .map(|c| {
                        let z = expected[(r, c)];
                        if z.im == 0.0 {
                            json!(z.re)
                        } else {
                            json!([z.re, z.im])
                        }
                    })
                    .collect()
            })
            .collect();
        let row_form = serde_json::to_string(&rows).unwrap();
        let saved_form = serde_json::to_string(&expected).unwrap();
        for input in [row_form, saved_form] {
            assert_eq!(decode(&input).unwrap(), expected, "{height} by {width}");
        }
    }
}

#[test]
fn empty_rows_and_saved_empty_shapes_preserve_prior_dimensions() {
    for (input, dimensions) in [
        ("[]", (0, 0)),
        ("[[]]", (0, 0)),
        ("[[],[],[]]", (0, 0)),
        ("[[],0,5]", (0, 5)),
        ("[[],3,0]", (3, 0)),
    ] {
        assert_eq!(decode(input).unwrap().shape(), dimensions, "{input}");
    }
}

#[test]
fn scalar_and_complex_values_keep_f32_rounding_and_signed_zero() {
    let scalar = decode("[[-0.0,16777217,1.40129846e-45,1e40,9223372586610589697]]").unwrap();
    let saved = decode(
        "[[[-0.0,-0.0],[16777217,-1],[1.40129846e-45,1],[1e40,0],[9223372586610589697,0]],1,5]",
    )
    .unwrap();
    let expected = [
        (-0.0f32).to_bits(),
        16777216f32.to_bits(),
        1,
        f32::INFINITY.to_bits(),
        0x5f00_0001, // An integer just past a float midpoint. Casting through f64 loses its last bit.
    ];
    for (c, bits) in expected.into_iter().enumerate() {
        assert_eq!(scalar[(0, c)].re.to_bits(), bits);
        assert_eq!(saved[(0, c)].re.to_bits(), bits);
    }
    assert_eq!(scalar[(0, 0)].im.to_bits(), 0);
    assert_eq!(saved[(0, 0)].im.to_bits(), (-0.0f32).to_bits());
}

#[test]
fn invalid_rows_coefficients_dimensions_and_trailing_values_are_rejected() {
    for input in [
        "[[1],[]]",
        "[[],[1]]",
        "[[1],1,1]",
        "[[[1,2,3]]]",
        "[[[1]]]",
        "[[null]]",
        "[[false]]",
        "[[[1,2]],1]",
        "[[[1,2]],1,2]",
        "[[[1,2]],1,1,4]",
        "[[[1,2]],1.0,1]",
        "[[[1,2]],-1,1]",
        "[[],18446744073709551615,2]",
    ] {
        assert!(decode(input).is_err(), "accepted malformed payload {input}");
    }
}
