"""Launch the authors' CryoAtom paper release on CPU using the benchmark settings."""
import argparse
import json
import os
from pathlib import Path
import sys
import tempfile

import esm
import numpy as np
import torch

from bounded_conv3d import conv3d


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path, help="Directory containing CryFold/build.py")
    parser.add_argument("--cache", required=True, type=Path, help="Torch cache containing hub/checkpoints")
    parser.add_argument("--map", required=True, type=Path)
    parser.add_argument("--fasta", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    source = args.source.resolve()
    cache = args.cache.resolve()
    sys.path.insert(0, str(source))
    os.environ["TORCH_HOME"] = str(cache)
    torch.set_num_threads(5)
    torch.nn.functional.conv3d = conv3d
    np.random.seed(42)
    torch.manual_seed(42)

    def load_esm2():
        name = "esm2_t33_650M_UR50D"
        folder = cache / "hub/checkpoints"
        with torch.serialization.safe_globals([argparse.Namespace]):
            weights = torch.load(folder / f"{name}.pt", map_location="cpu", weights_only=True, mmap=True)
        regression = torch.load(folder / f"{name}-contact-regression.pt", map_location="cpu", weights_only=True)
        return esm.pretrained.load_model_and_alphabet_core(name, weights, regression)

    esm.pretrained.esm2_t33_650M_UR50D = load_esm2
    from CryFold.build import main as build
    config = json.loads((source / "CryFold/config.json").read_text())
    config["UNet_Args"]["batch_size"] = 1
    with tempfile.TemporaryDirectory() as temp:
        config_file = Path(temp) / "cpu.json"
        config_file.write_text(json.dumps(config))
        sys.argv = ["build.py", "-v", str(args.map), "-s", str(args.fasta), "-d", "cpu",
                    "-o", str(args.output), "-k", "-c", str(config_file)]
        build()


if __name__ == "__main__":
    main()
