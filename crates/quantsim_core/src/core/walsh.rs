//! In-place, unnormalized Walsh–Hadamard transform in binary order.
pub(crate) fn transform<T>(values: &mut [T], butterfly: impl Fn(&mut T, &mut T)) {
    debug_assert!(values.len().is_power_of_two());
    let mut stride = 1;
    while stride < values.len() {
        for block in values.chunks_exact_mut(2 * stride) {
            let (lo, hi) = block.split_at_mut(stride);
            for (a, b) in lo.iter_mut().zip(hi) {
                butterfly(a, b);
            }
        }
        stride *= 2;
    }
}
