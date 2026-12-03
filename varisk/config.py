#!/usr/bin/env python
# -*- coding: utf-8 -*-
# @Author  : Shawe
# @Email   : wei.xu@catas.cn
# @Time    : 2026/10/25
# @Software: PyCharm
from __future__ import annotations
import sys, multiprocessing
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DATABASE = PROJECT_ROOT / "database"
CONDA_ENVS_DIR = Path(sys.prefix) / "conda-envs"

DATABASE_SUBDIRS = {"args": "ARGs", "hallmark": "Hallmark", "vfdb": "VFDB", "mobileog": "mobileOG", "genomad": "geNomad",
                    "platon": "Platon", "mobsuite": "MOBsuite", "gtdbtk": "GTDB", "pathogens": "PathogenDB"}

EXTERNAL_TOOLS = {"genomad": (CONDA_ENVS_DIR / "VirARG-geNomad", "genomad"),
                  "platon": (CONDA_ENVS_DIR / "VirARG-Platon", "platon"),
                  "mobsuite": (CONDA_ENVS_DIR / "VirARG-MOBsuite", "mob_recon"),
                  "gtdbtk": (CONDA_ENVS_DIR / "VirARG-GTDBTk", "gtdbtk")}

def submit_task(execute_command, command_dict: dict, task_count: int) -> list:
    """
    Execute multiple tasks in parallel using a process pool.

    Parameters
    ----------
    execute_command : callable
        Function used to execute each task.
    command_dict : dict
        Dictionary containing tasks to execute.
    task_count : int
        Number of parallel processes.

    Returns
    -------
    list
        Results of successfully completed tasks.
    """
    task_list = list(command_dict.values())

    with multiprocessing.Pool(processes=task_count) as pool:
        result_list = pool.map(execute_command, task_list, chunksize=1)

    result_list = [result for result in result_list if result is not None]

    return result_list
