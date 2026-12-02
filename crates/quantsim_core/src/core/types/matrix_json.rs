//! Decode row arrays and nalgebra's saved [coefficients, rows, columns] layout.
use nalgebra::{Complex, DMatrix};
use nalgebra_sparse::CsrMatrix;
use serde::de::{DeserializeSeed, Error, IgnoredAny, SeqAccess, Visitor};
use serde::{Deserialize, Deserializer};
use std::fmt;

type Value = Complex<f32>;

pub(super) fn deserialize_sparse<'de, D: Deserializer<'de>>(
    de: D,
) -> Result<CsrMatrix<Value>, D::Error> {
    #[derive(Deserialize)]
    struct SparseRows {
        nrows: usize,
        ncols: usize,
        row_offsets: Vec<usize>,
        col_indices: Vec<usize>,
        values: Vec<Value>,
    }

    let rows = SparseRows::deserialize(de)?;
    if rows.nrows != rows.ncols || !rows.nrows.is_power_of_two() {
        return Err(Error::custom("expected a square power-of-two gate matrix"));
    }
    // nalgebra-sparse 0.11 slices the index array before checking later offsets.
    // Check every bound before handing ownership to its sorted-row validator.
    if rows
        .row_offsets
        .iter()
        .any(|&offset| offset > rows.col_indices.len())
    {
        return Err(Error::custom(
            "sparse row offset exceeds the column index count",
        ));
    }
    CsrMatrix::try_from_csr_data(
        rows.nrows,
        rows.ncols,
        rows.row_offsets,
        rows.col_indices,
        rows.values,
    )
    .map_err(Error::custom)
}

pub(super) fn deserialize<'de, D: Deserializer<'de>>(de: D) -> Result<DMatrix<Value>, D::Error> {
    de.deserialize_seq(MatrixVisitor)
}

struct MatrixVisitor;

impl<'de> Visitor<'de> for MatrixVisitor {
    type Value = DMatrix<Value>;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("matrix rows or [column-major coefficients, rows, columns]")
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Self::Value, A::Error> {
        // The first array can be a row or the entire column-major payload. Grow
        // the backing vector from actual coefficients before trusting dimensions.
        let mut values = Vec::new();
        let mut nrows = 0;
        let mut ncols = 0;
        let mut first_all_pairs = false;
        loop {
            let before = values.len();
            match seq.next_element_seed(MatrixItem(&mut values))? {
                Some(Item::Array { all_pairs }) => {
                    let width = values.len() - before;
                    if nrows == 0 {
                        ncols = width;
                        first_all_pairs = all_pairs;
                    } else if width != ncols {
                        return Err(Error::custom(
                            "all rows must have the same number of columns",
                        ));
                    }
                    nrows += 1;
                }
                Some(Item::Dimension(rows)) if nrows == 1 && first_all_pairs => {
                    let cols: usize = seq
                        .next_element()?
                        .ok_or_else(|| Error::missing_field("columns"))?;
                    if seq.next_element::<IgnoredAny>()?.is_some() {
                        return Err(Error::custom("unexpected entry after matrix dimensions"));
                    }
                    if rows.checked_mul(cols) != Some(values.len()) {
                        return Err(Error::custom(
                            "matrix dimensions do not match coefficient count",
                        ));
                    }
                    return Ok(DMatrix::from_vec(rows, cols, values));
                }
                Some(Item::Dimension(_)) => return Err(Error::custom("expected a matrix row")),
                None => break,
            }
        }
        if ncols == 0 {
            return Ok(DMatrix::zeros(0, 0));
        }
        rows_to_columns(&mut values, nrows, ncols);
        Ok(DMatrix::from_vec(nrows, ncols, values))
    }
}

enum Item {
    Array { all_pairs: bool },
    Dimension(usize),
}

struct MatrixItem<'a>(&'a mut Vec<Value>);

impl<'de> DeserializeSeed<'de> for MatrixItem<'_> {
    type Value = Item;

    fn deserialize<D: Deserializer<'de>>(self, de: D) -> Result<Item, D::Error> {
        de.deserialize_any(self)
    }
}

impl<'de> Visitor<'de> for MatrixItem<'_> {
    type Value = Item;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("an array of coefficients or a nonnegative matrix dimension")
    }

    fn visit_u64<E: Error>(self, value: u64) -> Result<Item, E> {
        usize::try_from(value)
            .map(Item::Dimension)
            .map_err(E::custom)
    }

    fn visit_i64<E: Error>(self, value: i64) -> Result<Item, E> {
        usize::try_from(value)
            .map(Item::Dimension)
            .map_err(E::custom)
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Item, A::Error> {
        let mut all_pairs = true;
        while let Some(coefficient) = seq.next_element()? {
            self.0.push(match coefficient {
                Coefficient::Real(real) => {
                    all_pairs = false;
                    Value::new(real, 0.0)
                }
                Coefficient::Pair(pair) => pair,
            });
        }
        Ok(Item::Array { all_pairs })
    }
}

enum Coefficient {
    Real(f32),
    Pair(Value),
}

struct CoefficientVisitor;

impl<'de> Deserialize<'de> for Coefficient {
    fn deserialize<D: Deserializer<'de>>(de: D) -> Result<Self, D::Error> {
        de.deserialize_any(CoefficientVisitor)
    }
}

impl<'de> Visitor<'de> for CoefficientVisitor {
    type Value = Coefficient;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("a real number or [real, imaginary]")
    }

    fn visit_u64<E: Error>(self, value: u64) -> Result<Coefficient, E> {
        Ok(Coefficient::Real(value as f32))
    }

    fn visit_i64<E: Error>(self, value: i64) -> Result<Coefficient, E> {
        Ok(Coefficient::Real(value as f32))
    }

    fn visit_f64<E: Error>(self, value: f64) -> Result<Coefficient, E> {
        Ok(Coefficient::Real(value as f32))
    }

    fn visit_seq<A: SeqAccess<'de>>(self, seq: A) -> Result<Coefficient, A::Error> {
        Value::deserialize(serde::de::value::SeqAccessDeserializer::new(seq)).map(Coefficient::Pair)
    }
}

fn rows_to_columns(values: &mut [Value], rows: usize, cols: usize) {
    if rows == 1 || cols == 1 {
        return;
    }
    if rows == cols {
        // Tile the square transpose so both sides of each swap stay in cache.
        const TILE: usize = 32;
        for row_block in (0..rows).step_by(TILE) {
            for col_block in (0..=row_block).step_by(TILE) {
                for row in row_block..(row_block + TILE).min(rows) {
                    for col in col_block..(col_block + TILE).min(row) {
                        values.swap(row * cols + col, col * rows + row);
                    }
                }
            }
        }
        return;
    }

    // Rectangular input has longer permutation cycles. Rotate each cycle in
    // place with one visited bit per element, retaining the coefficient buffer.
    let mut visited = vec![0u64; values.len().div_ceil(64)];
    for start in 0..values.len() {
        if visited[start / 64] & (1 << (start % 64)) != 0 {
            continue;
        }
        let first = values[start];
        let mut dest = start;
        loop {
            visited[dest / 64] |= 1 << (dest % 64);
            let source = (dest % rows) * cols + dest / rows;
            if source == start {
                values[dest] = first;
                break;
            }
            values[dest] = values[source];
            dest = source;
        }
    }
}
