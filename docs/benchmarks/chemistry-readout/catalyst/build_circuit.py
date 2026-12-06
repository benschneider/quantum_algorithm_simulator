"""Build the local release worker using the locked native dependencies."""

from water_cycle import HERE, Path, build, sys

if __name__ == "__main__":
    build(
        Path(sys.argv[1]),
        HERE / "circuit_worker.rs",
        extra_crates=("libc", "rand", "serde_json"),
    )
