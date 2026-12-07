"""Disk-backed Stokes evidence with bounded live array memory.

Every array is written once to a private spool; completed runs assemble one
standard NumPy archive without reading arrays into RAM. On interruption the
spool and last report remain available as explicitly incomplete evidence.
"""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import re
import numpy as np


class StokesArchive:
    def __init__(self, output):
        self.output=Path(output)
        self.spool=self.output/"stokes-arrays"
        self.spool.mkdir()
        self.names=set()

    def __setitem__(self,name,array):
        if not re.fullmatch(r"[A-Za-z0-9_.+-]+",name) or name in self.names:
            raise ValueError("Invalid or duplicate Stokes array name")
        with (self.spool/(name+".npy")).open("xb") as stream:
            np.save(stream,np.asarray(array),allow_pickle=False)
        self.names.add(name)

    def update(self,arrays):
        for name,array in arrays.items():
            self[name]=array

    def finish(self):
        partial=self.output/"stokes.partial.npz"
        with ZipFile(partial,"x",compression=ZIP_DEFLATED,allowZip64=True) as archive:
            for name in sorted(self.names):
                source=self.spool/(name+".npy")
                archive.write(source,arcname=source.name)
        partial.replace(self.output/"stokes.npz")
        for name in self.names:
            (self.spool/(name+".npy")).unlink()
        self.spool.rmdir()
