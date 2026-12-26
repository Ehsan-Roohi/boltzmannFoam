"""CUDA subprocess for the D1 command."""

import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", type=Path)
    parser.add_argument("--restart", type=Path)
    parser.add_argument("--checkpoint", action="store_true")
    opts = parser.parse_args()
    try:
        import torch
        from .solver import solve
    except ImportError as exc:
        parser.error(
            f"{exc}. Set BOLTZMANN_CUDA_PYTHON to a Python with NumPy, CUDA PyTorch and Triton."
        )
    if not torch.cuda.is_available():
        parser.error(
            "D1 needs CUDA PyTorch and an NVIDIA GPU. Use --verify for existing results on CPU."
        )
    opts.case.mkdir(parents=True, exist_ok=False)
    solve(opts.case, save=opts.checkpoint, restart=opts.restart)


if __name__ == "__main__":
    main()
