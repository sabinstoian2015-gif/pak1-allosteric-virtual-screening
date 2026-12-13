#!/usr/bin/env bash
# Runs ON the instance. Isolated Python 3.9 venv with the versions MolGpKa was written for (no code patching).
set -euo pipefail
mkdir -p /root/molgpka && cd /root/molgpka
exec > >(tee -a /root/molgpka/SETUP_LOG.txt) 2>&1
echo "=== setup start $(date -Is)"
nvidia-smi -L | head -8 || true; python3 --version; nproc; free -g | sed -n 2p; df -h / | tail -1
python3 -m pip install --quiet --user --break-system-packages uv     # throw-away instance; Ubuntu 24.04 blocks plain pip
export PATH="$HOME/.local/bin:$PATH"
uv venv --python 3.9 /root/molgpka/venv39
source /root/molgpka/venv39/bin/activate
uv pip install "numpy<2" "pandas<2" scipy
uv pip install "torch==2.0.1+cpu" --extra-index-url https://download.pytorch.org/whl/cpu --index-strategy unsafe-best-match
uv pip install "torch_geometric==2.3.1" "rdkit==2023.9.6" openbabel-wheel
uv pip install torch_scatter -f https://data.pyg.org/whl/torch-2.0.0+cpu.html
[ -d MolGpKa ] || git clone https://github.com/Xundrug/MolGpKa.git
( cd MolGpKa && echo "MolGpKa commit: $(git rev-parse HEAD)" && sha256sum models/weight_acid.pth models/weight_base.pth )
python - <<'PY'
import torch, torch_geometric, torch_scatter, rdkit, numpy, pandas
from openbabel import pybel, openbabel as _ob; print("openbabel", _ob.OBReleaseVersion())
print("python OK | torch", torch.__version__, "| torch_geometric", torch_geometric.__version__, "| torch_scatter", torch_scatter.__version__, "| rdkit", rdkit.__version__, "| numpy", numpy.__version__, "| pandas", pandas.__version__)
PY
echo "=== setup end $(date -Is)"
