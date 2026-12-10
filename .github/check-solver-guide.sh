#!/usr/bin/env bash
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
core="$root/crates/quantsim_core"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

cp "$core/Cargo.lock" "$tmp/Cargo.lock"
cp "$root/docs/solver-selection.md" "$tmp/guide.md"
printf '%s\n' '#![doc = include_str!("guide.md")]' > "$tmp/guide.rs"
cat > "$tmp/Cargo.toml" <<MANIFEST
[package]
name = "solver-guide-check"
version = "0.0.0"
edition = "2021"
[lib]
path = "guide.rs"
[dependencies]
quantsim_core = { path = "$core", features = ["quadratic-stabilizer-index", "mps-ladder"] }
MANIFEST

cargo test --doc --release --offline --manifest-path "$tmp/Cargo.toml" --target-dir "$core/target"
