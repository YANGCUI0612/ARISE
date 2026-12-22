"""Command-line interface of ARISE.

    arise sites      --config config.yaml    stage 1: regulatory sites and AlphaGenome perturbation
    arise reach      --config config.yaml    stage 2: gene-site pairs and set network
    arise response   --config config.yaml    stage 3: response features and multilayer perceptron
    arise relevance  --config config.yaml    stage 4: association with AR mRNA in tumors
    arise integrate  --config config.yaml    stage 5: percentile product and permutation FDR
    arise run        --config config.yaml    all five stages in order

Every stage reads its inputs from the config file and from the output directory, and writes
its results to the output directory.
"""

from __future__ import annotations

import argparse
import importlib
import logging
import time
from collections.abc import Sequence

from arise import __version__
from arise.config import load_config

#: Sub-command, module and description of every stage, in pipeline order.
STAGES = (
    (
        "sites",
        "arise.sites",
        "Stage 1: select the AR sites and predict the effect of scrambling each site with AlphaGenome.",
    ),
    ("reach", "arise.reach", "Stage 2: pair genes with sites and train the set network (Reach score)."),
    (
        "response",
        "arise.response",
        "Stage 3: compute the response features and train the multilayer perceptron (Response score).",
    ),
    (
        "relevance",
        "arise.relevance",
        "Stage 4: compute the association of every gene with AR mRNA in tumors (Relevance).",
    ),
    (
        "integrate",
        "arise.integrate",
        "Stage 5: multiply the percentiles of the three layers and compute the permutation FDR.",
    ),
)

log = logging.getLogger("arise")


def run_stage(name: str, config_path: str) -> None:
    """Run one stage with the settings of a config file."""
    module = dict((stage, module) for stage, module, _ in STAGES)[name]
    started = time.time()
    log.info("stage %s", name)
    importlib.import_module(module).run(load_config(config_path))
    log.info("stage %s finished in %.0f s", name, time.time() - started)


def build_parser() -> argparse.ArgumentParser:
    """Create the argument parser with one sub-command per stage and ``run`` for all stages."""
    parser = argparse.ArgumentParser(
        prog="arise", description="ARISE: Androgen Receptor Integrative Screening of Effectors."
    )
    parser.add_argument("--version", action="version", version=f"arise {__version__}")
    commands = parser.add_subparsers(dest="command", required=True, metavar="command")
    for name, _, description in STAGES:
        command = commands.add_parser(name, help=description, description=description)
        command.add_argument("-c", "--config", required=True, help="YAML config file of the run")
    command = commands.add_parser(
        "run", help="Run all five stages in order.", description="Run all five stages in order."
    )
    command.add_argument("-c", "--config", required=True, help="YAML config file of the run")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point of the ``arise`` command."""
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s | %(message)s", datefmt="%H:%M:%S")
    logging.getLogger("numexpr").setLevel(logging.WARNING)
    names = [name for name, _, _ in STAGES] if args.command == "run" else [args.command]
    for name in names:
        run_stage(name, args.config)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
