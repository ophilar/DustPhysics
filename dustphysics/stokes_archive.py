"""Disk-backed Stokes evidence with bounded live array memory.

Every array is written once to a private spool; completed runs assemble one
standard NumPy archive without reading arrays into RAM. On interruption the
spool and last report remain available as explicitly incomplete evidence.
"""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import os
import re
from math import prod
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
        path=self.spool/(name+".npy")
        stream=path.open("xb")
        try:
            with stream:
                np.save(stream,np.asarray(array),allow_pickle=False)
        except BaseException:
            path.unlink()
            raise
        self.names.add(name)

    def read(self,name):
        """Read one frame from the private spool; retain no file mapping."""
        if name not in self.names:
            raise KeyError(name)
        frame=np.load(self.spool/(name+".npy"),allow_pickle=False)
        frame.setflags(write=False)
        return frame

    def update(self,arrays):
        for name,array in arrays.items():
            self[name]=array

    def finish(self):
        partial=self.output/"stokes.partial.npz"
        final=self.output/"stokes.npz"
        if final.exists():
            raise FileExistsError(final)
        # Exclusively reserve our temporary file. Preserve the spool on any
        # failed compression or publication; never replace existing evidence.
        stream=partial.open("xb")
        try:
            with stream:
                with ZipFile(stream,"w",compression=ZIP_DEFLATED,allowZip64=True) as archive:
                    for name in sorted(self.names):
                        source=self.spool/(name+".npy")
                        archive.write(source,arcname=source.name)
                stream.flush()
                os.fsync(stream.fileno())
            os.link(partial,final)
        finally:
            partial.unlink()
        for name in self.names:
            (self.spool/(name+".npy")).unlink()
        self.spool.rmdir()

def load_float_array(archive,key,*,max_frame_bytes,shape,allow_nan=False,stokes=False):
    """Validate NPY shape, dtype and payload before allocating one array."""
    if type(max_frame_bytes) is not int or max_frame_bytes<1:
        raise ValueError("Require positive frame memory budget")
    member=archive.getinfo(key+".npy")
    if member.file_size>max_frame_bytes+65536:
        raise ValueError("Stokes frame exceeds byte budget")
    with archive.open(member) as stream:
        version=np.lib.format.read_magic(stream)
        if version==(1,0):
            actual,_,dtype=np.lib.format.read_array_header_1_0(stream)
        elif version==(2,0):
            actual,_,dtype=np.lib.format.read_array_header_2_0(stream)
        else:
            raise ValueError("Unsupported native NPY header")
        if (not actual or any(type(n) is not int or n<1 for n in actual)
                or dtype.kind!="f" or dtype.itemsize not in (4,8)
                or (shape is not None and actual!=shape)
                or (stokes and (len(actual)!=3 or actual[-1]!=4))):
            raise ValueError("Unexpected Stokes frame shape or type")
        payload=prod(actual)*dtype.itemsize
        if payload>max_frame_bytes or stream.tell()+payload!=member.file_size:
            raise ValueError("Stokes frame exceeds byte budget or has invalid payload size")
        stream.seek(0)
        frame=np.load(stream,allow_pickle=False)
    if np.isinf(frame).any() or (not allow_nan and np.isnan(frame).any()):
        raise ValueError("Nonfinite scientific array")
    return frame


def load_stokes_frame(archive,key,*,max_frame_bytes,shape=None):
    if shape is None:
        # Infer the first frame shape for the cinematic renderer, while
        # checking dimensionality and payload size before allocation.
        return load_float_array(archive,key,max_frame_bytes=max_frame_bytes,shape=None,
                                stokes=True)
    if len(shape)!=3 or shape[-1]!=4:
        raise ValueError("Require HxWx4 Stokes frame")
    return load_float_array(archive,key,max_frame_bytes=max_frame_bytes,shape=shape)
