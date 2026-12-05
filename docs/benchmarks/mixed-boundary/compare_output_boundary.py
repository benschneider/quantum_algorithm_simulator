"""Include held-out shuffles and allow promotion from compact to blocks."""

from pathlib import Path
import sys

from compare_order_search import compare


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]), boundary=True)
