import json
import tempfile
from pathlib import Path

from . import __version__
from .nomination import nominate_windows
from .preparation import prepare_alignments


def prepare_windows(
    anchors_path, samples_path, output_dir, *, data_root=None, max_anchor_step=5,
    max_window_bp=100_000, min_donors=2, per_subgenome=None, controls_per_subgenome=0,
    control_flank_bp=1000,
):
    """Nominate syntenic windows and publish a complete `project` input directory."""
    anchors_path = Path(anchors_path).resolve()
    samples_path = Path(samples_path).resolve()
    output_dir = Path(output_dir).resolve()
    data_root = Path(data_root).resolve() if data_root is not None else samples_path.parent
    if output_dir.exists():
        raise FileExistsError(f"output directory already exists: {output_dir}")
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".brassitrace-", dir=output_dir.parent) as work_dir:
        work = Path(work_dir)
        nominations = nominate_windows(
            anchors_path, samples_path, work / "donor_windows.tsv", data_root=data_root,
            max_anchor_step=max_anchor_step, max_window_bp=max_window_bp, min_donors=min_donors,
        )
        staged = prepare_alignments(
            nominations, anchors_path, samples_path, work / "prepared", data_root=data_root,
            per_subgenome=per_subgenome, controls_per_subgenome=controls_per_subgenome,
            control_flank_bp=control_flank_bp,
        )
        nominations.rename(staged / nominations.name)
        metadata = {
            "brassitrace": __version__,
            "anchors": str(anchors_path),
            "samples": str(samples_path),
            "data_root": str(data_root),
            "max_anchor_step": max_anchor_step,
            "max_window_bp": max_window_bp,
            "min_donors": min_donors,
            "per_subgenome": per_subgenome,
            "controls_per_subgenome": controls_per_subgenome,
            "control_flank_bp": control_flank_bp,
        }
        (staged / "prepare_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
        staged.rename(output_dir)
    return output_dir
