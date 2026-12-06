"""Locate profile tools built for the bundled interpreter and operating system."""
import platform
import sys
from pathlib import Path


def extensions(root):
    system = {'darwin': 'mac', 'linux': 'linux'}.get(sys.platform)
    arch = platform.machine().lower()
    arch = {'amd64': 'x86_64', 'aarch64': 'arm64'}.get(arch, arch)
    if (system, arch) not in {('mac','arm64'), ('mac','x86_64'), ('linux','x86_64')}:
        raise RuntimeError(f'No bundled profile runtime for {sys.platform}/{arch}')
    return Path(root)/'vendor'/system/'extensions'/arch
