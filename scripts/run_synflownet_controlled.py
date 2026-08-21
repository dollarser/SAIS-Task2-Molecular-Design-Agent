#!/usr/bin/env python3
"""Run a resource-bounded SynFlowNet trainer against an async Boltz queue."""
from __future__ import annotations

import argparse
from pathlib import Path

import torch
import wandb
import yaml
from loguru import logger

from synflownet.config import Config
from synflownet.tasks.async_reward_task import AsyncRewardTrainer


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    config_path = args.config.resolve()
    settings = yaml.safe_load(config_path.read_text(encoding="utf-8"))

    cfg = Config.empty()
    cfg.log_dir = settings["log_dir"]
    cfg.device = "cuda" if torch.cuda.is_available() else "cpu"
    cfg.seed = int(settings.get("seed", 20260820))
    cfg.num_training_steps = int(settings.get("num_training_steps", 2_000))
    cfg.checkpoint_every = int(settings.get("checkpoint_every", 250))
    cfg.print_every = int(settings.get("print_every", 10))
    cfg.replay.reward_queue_path = settings["reward_queue_path"]
    cfg.replay.persistent_replay_path = settings["persistent_replay_path"]
    cfg.replay.reward_queue_max_size = int(settings.get("reward_queue_max_size", 512))
    cfg.replay.persistent_replay_max_size = int(settings.get("persistent_replay_max_size", 100_000))
    cfg.replay.persistent_replay_last_to_random_ratio = 0.5
    cfg.replay.halt_training_when_queue_is_full = False
    cfg.replay.warmup = int(settings.get("warmup", 32))
    cfg.replay.num_from_replay = int(settings.get("batch_size", 16))
    cfg.replay.num_new_samples = int(settings.get("batch_size", 16))
    cfg.cond.temperature.sample_dist = "constant"
    cfg.cond.temperature.dist_params = [float(settings.get("temperature", 36.0))]
    cfg.algo.train_random_action_prob = float(settings.get("random_action_prob", 0.2))

    Path(cfg.log_dir).mkdir(parents=True, exist_ok=True)
    logger.remove()
    logger.add(lambda message: print(message, end=""), level="INFO")
    logger.add(str(Path(cfg.log_dir) / "trainer.log"), level="INFO")
    logger.info(f"Controlled SynFlowNet config:\n{yaml.safe_dump(settings, sort_keys=False)}")
    wandb.init(project="sais-task2-synflownet", mode="disabled")
    trainer = AsyncRewardTrainer(cfg)
    trainer.run()


if __name__ == "__main__":
    main()
