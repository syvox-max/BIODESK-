#!/usr/bin/env bash
# Run once inside WSL (Ubuntu):  bash install.sh
set -e
CONDA="$HOME/miniforge3/bin/conda"
if [ ! -x "$CONDA" ]; then
  wget -O /tmp/miniforge.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
  bash /tmp/miniforge.sh -b -p "$HOME/miniforge3"
fi
"$CONDA" create -y -n bio -c conda-forge -c bioconda --strict-channel-priority python fastqc fastp trimmomatic unicycler
echo
echo "Done. Start BioDesk with:"
echo "  bash start.sh"
