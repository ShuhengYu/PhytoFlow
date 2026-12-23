"""Use the standard encrypted CI handoff under a distinct universal2 name."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import ci_handoff


if __name__ == "__main__":
    ci_handoff.ARCHIVES["macOS-universal2"] = "PhytoFlow-macOS-universal2.zip"
    ci_handoff.main()
