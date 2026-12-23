#!/usr/bin/env bash
# Set up the Linux side of this project: Python, RDKit, Open Babel, AutoDock Vina.
#
# Run this INSIDE WSL, once, after `wsl --install` and a reboot:
#
#   cd "/mnt/c/Users/preva/OneDrive/Documents/Prevail's Folder/research/ehirta-raas"
#   bash scripts/00_setup_wsl.sh
#
# Why Linux at all: Smart App Control on the Windows side blocks RDKit's
# unsigned DLLs, and Open Babel and AutoDock Vina have no convenient Windows
# packages either. All three install cleanly here.
#
# The virtual environment is deliberately created in the Linux home directory,
# not under /mnt/c. Virtual environments on the Windows filesystem are slow,
# and OneDrive has already eaten one pyvenv.cfg in this project.

set -euo pipefail

VENV="${HOME}/.venvs/ehirta"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

say() { printf '\n\033[1m== %s\033[0m\n' "$*"; }

say "Repository"
echo "  ${REPO}"
if [[ "${REPO}" == /mnt/* ]]; then
  echo "  (on the Windows filesystem; fine for this data size, just slower)"
fi

say "System packages"
SUDO=""
[[ "${EUID}" -ne 0 ]] && SUDO="sudo"

${SUDO} apt-get update -qq

# Essential: without these nothing downstream runs.
# python3-venv is split out of the stdlib on Debian and Ubuntu.
# openbabel does SDF -> PDBQT conversion in script 06.
${SUDO} apt-get install -y --no-install-recommends \
  python3 python3-venv python3-pip openbabel

# Optional: AutoDock Vina lives in universe and is not always available.
# It is not needed until script 09, so a failure here must not abort the
# RDKit installation that scripts 05 and 06 depend on.
if ! ${SUDO} apt-get install -y --no-install-recommends autodock-vina; then
  echo "  NOTE: autodock-vina not installed from apt."
  echo "        Not needed until script 09. Install later from"
  echo "        https://github.com/ccsb-scripps/AutoDock-Vina/releases"
fi

say "Python environment"
if [[ ! -d "${VENV}" ]]; then
  python3 -m venv "${VENV}"
  echo "  created ${VENV}"
else
  echo "  reusing ${VENV}"
fi
# shellcheck disable=SC1091
source "${VENV}/bin/activate"
python -m pip install --quiet --upgrade pip
# rdkit : 3D embedding and minimisation, script 05
# meeko : SDF -> PDBQT, script 06. This is Vina 1.2's own ligand prep tool.
#         Open Babel is NOT used for ligands: its Gasteiger charges sum to
#         zero regardless of formal charge, silently neutralising every
#         carboxylate. gemmi and scipy are both undeclared runtime
#         dependencies of meeko 0.9: gemmi for the import, scipy for
#         mk_export, which fails only once you try to read results back.
python -m pip install --quiet rdkit meeko gemmi scipy

say "Verification"
python - <<'PY'
import sys
print(f"  python        {sys.version.split()[0]}")
from rdkit import Chem
from rdkit.Chem import AllChem
print(f"  rdkit         {Chem.rdBase.rdkitVersion}")
import meeko
print(f"  meeko         {meeko.__version__}")
m = Chem.AddHs(Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O"))
params = AllChem.ETKDGv3(); params.randomSeed = 0xF00D
assert AllChem.EmbedMolecule(m, params) == 0, "ETKDG embedding failed"
assert AllChem.MMFFOptimizeMolecule(m, maxIters=200) in (0, 1), "MMFF failed"
print("  embed+MMFF    ok")
PY

obabel_v="$(obabel -V 2>&1 | head -1 || echo 'MISSING')"
echo "  open babel    ${obabel_v}"

if command -v vina >/dev/null 2>&1; then
  echo "  vina          $(vina --version 2>&1 | head -1)"
elif command -v autodock-vina >/dev/null 2>&1; then
  echo "  vina          $(autodock-vina --version 2>&1 | head -1) (as 'autodock-vina')"
else
  echo "  vina          MISSING - install manually from https://vina.scripps.edu"
fi

say "Ready"
cat <<EOF
Activate this environment in any new shell:

  source ${VENV}/bin/activate

Then run the ligand preparation that Windows could not:

  cd "${REPO}"
  python scripts/05_prepare_ligands.py

Scripts 01 to 04 have already been run on the Windows side and their outputs
are in data/. They do not need re-running; their provenance entries record
the original pull times and re-running would only add duplicate entries.
EOF
