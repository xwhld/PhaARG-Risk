#!/usr/bin/env python
# -*- coding: utf-8 -*-
# @Author  : Shawe
# @Email   : wei.xu@catas.cn
# @Time    : 2026/11/02
# @Software: PyCharm
"""Install the isolated Conda environments required by PhaARG-Risk."""

import argparse, json, os, shutil, subprocess, sys
from pathlib import Path
from loguru import logger

TOOLS = (("PhaARG-geNomad", "genomad=1.13.0", "genomad"), ("PhaARG-GTDBTk", "gtdbtk=2.8.0", "gtdbtk"), ("PhaARG-MOBsuite", "mob_suite=3.1.9", "mob_recon"), ("PhaARG-Platon", "platon=1.8", "platon"))
CHANNELS = ("-c", "conda-forge", "-c", "bioconda", "--strict-channel-priority")
MOBSUITE_DEPS = ("python=3.11", "pip", "numpy>=1.11.1,<1.23.5", "pandas>=0.22,<=1.5.3", "pytables", "biopython>=1.8,<2", "pycurl>=7.43.0", "scipy>=1.1.0", "ete3>=3.1.3", "six", "blast>=2.9.0,<2.16.0", "mash>=2.0", "libsqlite<3.49")


def run_quietly(command: list[str], timeout: int | None = None) -> subprocess.CompletedProcess:
    """Run a command without displaying its output."""
    return subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=timeout)


def package_installed(prefix: Path, package: str) -> bool:
    """Check Conda metadata or pip metadata for the requested package version."""
    package_name, _, version = package.partition("=")
    for record in (prefix / "conda-meta").glob(f"{package_name}-*.json"):
        try:
            metadata = json.loads(record.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if metadata.get("name") == package_name and (not version or metadata.get("version") == version):
            return True

    if package_name == "mob_suite":
        python = prefix / "bin" / "python"
        if python.is_file():
            result = run_quietly([str(python), "-c", "from importlib.metadata import version; print(version('mob-suite'))"])
            return result.returncode == 0 and result.stdout.strip().splitlines()[-1:] == [version]
    return False


def validate_tool(prefix: Path, package: str, executable: str) -> None:
    """Validate the installed package version and executable."""
    if not package_installed(prefix, package):
        raise RuntimeError(f"Required package or version is missing in {prefix}: {package}")
    tool_path = prefix / "bin" / executable
    if not tool_path.is_file() or not os.access(tool_path, os.X_OK):
        raise RuntimeError(f"Executable not found or not executable: {tool_path}")
    try:
        result = run_quietly([str(tool_path), "--help"], timeout=60)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeError(f"Executable is not usable: {tool_path}: {exc}") from exc
    if result.returncode != 0:
        raise RuntimeError(f"Executable check failed: {tool_path}\n{(result.stdout or '').strip()[-2000:]}")


def install_tool(conda: str, env_dir: Path, name: str, package: str, executable: str) -> None:
    """Skip usable existing environments; quietly create missing environments."""
    prefix = env_dir / name
    if prefix.exists():
        if not (prefix / "conda-meta" / "history").is_file():
            raise RuntimeError(f"Path exists but is not a recognized Conda environment: {prefix}")
        validate_tool(prefix, package, executable)
        logger.success(f"Environment is ready, skipping installation: {name} ({package})")
        return

    logger.info(f"Installing {package} in {prefix} ...")
    result = run_quietly([conda, "create", "-y", "-p", str(prefix), *CHANNELS, package])
    if result.returncode != 0:
        raise RuntimeError(f"Conda installation failed for {name} (exit code {result.returncode}):\n{result.stdout.strip()}")
    validate_tool(prefix, package, executable)
    logger.success(f"Installed and verified: {name}")


def install_mobsuite(conda: str, env_dir: Path) -> None:
    """Install MOB-suite with Conda first and use Conda dependencies plus pip as fallback."""
    name, package, executable = ("PhaARG-MOBsuite", "mob_suite=3.1.9", "mob_recon")
    prefix = env_dir / name

    if prefix.exists():
        if not (prefix / "conda-meta" / "history").is_file():
            raise RuntimeError(f"Path exists but is not a recognized Conda environment: {prefix}")
        validate_tool(prefix, package, executable)
        logger.success(f"Environment is ready, skipping installation: {name} ({package})")
        return

    logger.info(f"Installing {package} in {prefix} ...")
    primary = run_quietly([conda, "create", "-y", "-p", str(prefix), *CHANNELS, package])
    if primary.returncode == 0:
        validate_tool(prefix, package, executable)
        logger.success(f"Installed and verified: {name} (Conda)")
        return

    logger.warning("Standard MOB-suite Conda installation failed; switching to the Conda + pip fallback.")
    fallback = run_quietly([conda, "create", "-y", "-p", str(prefix), *CHANNELS, "--solver", "libmamba", *MOBSUITE_DEPS])
    if fallback.returncode != 0:
        raise RuntimeError(f"MOB-suite fallback dependency installation failed (exit code {fallback.returncode}):\n{fallback.stdout.strip()}")

    pip_result = run_quietly([conda, "run", "-p", str(prefix), "python", "-m", "pip", "install", "--no-deps", "mob-suite==3.1.9"])
    if pip_result.returncode != 0:
        raise RuntimeError(f"MOB-suite pip installation failed (exit code {pip_result.returncode}):\n{pip_result.stdout.strip()}")

    validate_tool(prefix, package, executable)
    logger.success(f"Installed and verified: {name} (Conda dependencies + pip)")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Install the four isolated Conda environments required by PhaARG-Risk."
    )
    parser.parse_args()

    logger.remove()
    logger.add(sys.stderr, level="INFO", format="{time:YYYY-MM-DD HH:mm:ss} {level} {message}")
    conda = shutil.which(os.environ.get("CONDA_EXE") or "conda")
    if not conda:
        logger.error("Conda was not found.")
        return 1

    active_prefix = os.environ.get("CONDA_PREFIX")
    if not active_prefix or Path(active_prefix).resolve() != Path(sys.prefix).resolve():
        logger.error(f"Conda environment mismatch: CONDA_PREFIX={active_prefix}, sys.prefix={sys.prefix}")
        return 1

    env_dir = Path(sys.prefix) / "conda-envs"
    try:
        env_dir.mkdir(parents=True, exist_ok=True)
        for index, (name, package, executable) in enumerate(TOOLS, start=1):
            logger.info(f"[{index}/{len(TOOLS)}] {name}")
            if name == "PhaARG-MOBsuite":
                install_mobsuite(conda, env_dir)
            else:
                install_tool(conda, env_dir, name, package, executable)
    except (OSError, RuntimeError, subprocess.SubprocessError) as exc:
        logger.error(str(exc))
        return 1

    logger.success("All four isolated environments are ready.")
    logger.info(f"Environment directory: {env_dir}")
    logger.info("Next: download and configure the reference databases.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
