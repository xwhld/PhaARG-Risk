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


def resolve_database_paths(database_root=None, required=None):
    """Resolve and validate database subdirectories under one database root.

    Parameters
    ----------
    database_root : Path or None, optional
        Directory directly containing the VirARG-Risk database subdirectories.
        Defaults to the database directory bundled beside the package.
    required : tuple or list of str or None, optional
        Keys from DATABASE_SUBDIRS that must exist. If omitted, all database
        subdirectories are required.

    Returns
    -------
    tuple
        (resolved database root, dictionary of resolved subdirectory paths).

    Notes
    -----
    Path.resolve() follows symbolic links. This allows, for example,
    database/GTDB to point to an external GTDB release directory.
    """
    root = Path(database_root).expanduser() if database_root is not None else DEFAULT_DATABASE
    try:
        root = root.resolve(strict=True)
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"Database root does not exist: {root}") from exc

    if not root.is_dir():
        raise NotADirectoryError(f"Database root is not a directory: {root}")

    required_keys = tuple(DATABASE_SUBDIRS) if required is None else tuple(required)
    unknown_keys = [key for key in required_keys if key not in DATABASE_SUBDIRS]
    if unknown_keys:
        raise KeyError(f"Unknown database keys: {', '.join(unknown_keys)}")

    resolved = {}
    missing = []
    for key in required_keys:
        subdir = root / DATABASE_SUBDIRS[key]
        if not subdir.is_dir():
            missing.append(DATABASE_SUBDIRS[key])
        else:
            resolved[key] = subdir.resolve(strict=True)

    if missing:
        missing_text = ", ".join(f"{name}/" for name in missing)
        raise FileNotFoundError(
            f"Missing required database subdirectories under {root}: {missing_text}. "
            "The --database path must directly contain the expected database folders."
        )

    return root, resolved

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
