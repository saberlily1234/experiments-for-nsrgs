# Copyright (c) 2014-2020, Enthought, Inc.
import tarfile
from pathlib import Path

from mayavi import mlab

# Keep the archive and extracted mesh beside this script.
script_dir = Path(__file__).resolve().parent
archive_path = script_dir / "lucy.tar.gz"
extract_dir = script_dir / "lucy_data"

if not archive_path.is_file():
    try:
        from urllib import urlopen
    except ImportError:
        from urllib.request import urlopen
    print("Downloading lucy.tar.gz from Stanford...")
    opener = urlopen(
            'http://graphics.stanford.edu/data/3Dscanrep/lucy.tar.gz')
    archive_path.write_bytes(opener.read())

extract_dir.mkdir(exist_ok=True)
with tarfile.open(archive_path) as lucy_tar_file:
    lucy_tar_file.extractall(extract_dir)

lucy_ply_file = extract_dir / "lucy.ply"

mlab.pipeline.surface(mlab.pipeline.open(str(lucy_ply_file)))
mlab.show()
