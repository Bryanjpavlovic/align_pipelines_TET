"""Run the archived panel recipe from this directory or its staged worker ZIP."""

from pathlib import Path
import os
import sys
import tempfile
import zipfile

DATA = (
    "panel_inputs.json.gz",
    "human_masks.json",
    "barney_cache_bindings.json",
    "barney_comparators.json",
    "barney_windows.json.gz",
    "handoff_template.md",
)


def main():
    sys.dont_write_bytecode = True
    source = Path(sys.argv[0]).resolve()
    with tempfile.TemporaryDirectory(prefix="tet_final_panel_", dir=os.environ.get("TMPDIR")) as tmp:
        root = Path(tmp)
        if source.is_dir():
            # A byte-stable snapshot binds worker receipts to the actual installed source.
            package = root / "Tet_Final_Phase_Panel.zip"
            members = [source / name for name in (*DATA, "__main__.py")]
            members.extend(sorted(source.glob("panel_*.py")))
            with zipfile.ZipFile(package, "x") as archive:
                for path in members:
                    archive.writestr(zipfile.ZipInfo(path.name), path.read_bytes())
        else:
            package = source
        with zipfile.ZipFile(package) as archive:
            for member in archive.infolist():
                if Path(member.filename).name != member.filename or member.filename in (".", ".."):
                    raise ValueError("Expected flat panel package")
                if ((member.external_attr >> 16) & 0o170000) == 0o120000:
                    raise ValueError("Symlinks are not permitted")
            archive.extractall(root)
        sys.path.insert(0, str(root))
        from panel_launch import main as dispatch

        dispatch(package, sys.argv[1:])


if __name__ == "__main__":
    main()
