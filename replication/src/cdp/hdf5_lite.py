"""Minimal reader for MATLAB v7.3 (HDF5) .mat files through the system libhdf5 (ctypes) - used when h5py is not installed.

Only what the replication needs: list the variables of a file and read numeric arrays by name.  MATLAB stores arrays column-major and
HDF5 reports the dimensions in C order, so a dataset of shape (n3, n2, n1) is the MATLAB array (n1, n2, n3); `read` returns the MATLAB-shaped
array (a transposed view, same values as scipy.io.loadmat would give for a v7 file).  Subsets along the LAST MATLAB dimension can be
read (`read(..., last=slice(a, b))`) so that a 2 GB cube never has to sit in memory.
"""
import ctypes, ctypes.util, glob, os
import numpy as np

_lib = None

def _load():
    global _lib
    if _lib is not None: return _lib
    cands = [ctypes.util.find_library("hdf5_serial"), ctypes.util.find_library("hdf5")]
    cands += sorted(glob.glob("/usr/lib/*/libhdf5*.so*")) + sorted(glob.glob("/usr/lib/libhdf5*.so*")) + sorted(glob.glob("/usr/local/lib/libhdf5*.so*"))
    for c in cands:
        if not c: continue
        try:
            lib = ctypes.CDLL(c); lib.H5open(); _lib = lib; break
        except OSError:
            continue
    if _lib is None: raise ImportError("no usable libhdf5 found (install h5py, or libhdf5)")
    lib = _lib
    hid = ctypes.c_int64
    lib.H5Fopen.restype = hid; lib.H5Fopen.argtypes = [ctypes.c_char_p, ctypes.c_uint, hid]
    lib.H5Fclose.argtypes = [hid]
    lib.H5Dopen2.restype = hid; lib.H5Dopen2.argtypes = [hid, ctypes.c_char_p, hid]
    lib.H5Dclose.argtypes = [hid]
    lib.H5Dget_space.restype = hid; lib.H5Dget_space.argtypes = [hid]
    lib.H5Dget_type.restype = hid; lib.H5Dget_type.argtypes = [hid]
    lib.H5Sclose.argtypes = [hid]; lib.H5Tclose.argtypes = [hid]
    lib.H5Sget_simple_extent_ndims.argtypes = [hid]
    lib.H5Sget_simple_extent_dims.argtypes = [hid, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64)]
    lib.H5Sselect_hyperslab.argtypes = [hid, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
                                         ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64)]
    lib.H5Screate_simple.restype = hid; lib.H5Screate_simple.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64)]
    lib.H5Dread.argtypes = [hid, hid, hid, hid, hid, ctypes.c_void_p]
    lib.H5Gget_num_objs.argtypes = [hid, ctypes.POINTER(ctypes.c_uint64)]
    lib.H5Gget_objname_by_idx.argtypes = [hid, ctypes.c_uint64, ctypes.c_char_p, ctypes.c_size_t]
    lib.H5Gopen2.restype = hid; lib.H5Gopen2.argtypes = [hid, ctypes.c_char_p, hid]
    lib.H5Gclose.argtypes = [hid]
    lib.H5Eset_auto2.argtypes = [hid, ctypes.c_void_p, ctypes.c_void_p]
    lib.H5Eset_auto2(0, None, None)               # no HDF5 error stack printed to stderr
    return lib

def _native_double(): return ctypes.c_int64.in_dll(_load(), "H5T_NATIVE_DOUBLE_g").value

class File:
    def __init__(self, path):
        self.lib = _load(); self.path = path
        self.fid = self.lib.H5Fopen(path.encode(), 0, 0)
        if self.fid < 0: raise OSError(f"{path}: not an HDF5 file")
    def close(self):
        if self.fid >= 0: self.lib.H5Fclose(self.fid); self.fid = -1
    __enter__ = lambda self: self
    def __exit__(self, *a): self.close()

    def keys(self):
        g = self.lib.H5Gopen2(self.fid, b"/", 0); n = ctypes.c_uint64(); self.lib.H5Gget_num_objs(g, ctypes.byref(n)); out = []
        for i in range(n.value):
            buf = ctypes.create_string_buffer(256); self.lib.H5Gget_objname_by_idx(g, i, buf, 256); out.append(buf.value.decode())
        self.lib.H5Gclose(g); return [k for k in out if not k.startswith("#")]

    def shape(self, name):
        d = self.lib.H5Dopen2(self.fid, name.encode(), 0)
        if d < 0: raise KeyError(name)
        s = self.lib.H5Dget_space(d); nd = self.lib.H5Sget_simple_extent_ndims(s); dims = (ctypes.c_uint64 * nd)()
        self.lib.H5Sget_simple_extent_dims(s, dims, None); self.lib.H5Sclose(s); self.lib.H5Dclose(d)
        return tuple(int(x) for x in dims)[::-1]          # MATLAB order

    def read(self, name, last=None):
        """MATLAB-shaped float64 array.  `last`: slice along the last MATLAB dimension (e.g. slice(0, 199))."""
        lib = self.lib; d = lib.H5Dopen2(self.fid, name.encode(), 0)
        if d < 0: raise KeyError(name)
        s = lib.H5Dget_space(d); nd = lib.H5Sget_simple_extent_ndims(s); dims = (ctypes.c_uint64 * nd)()
        lib.H5Sget_simple_extent_dims(s, dims, None); cshape = [int(x) for x in dims]
        mem_space = 0
        if last is not None:
            a, b, _ = last.indices(cshape[0]); start = (ctypes.c_uint64 * nd)(*([a] + [0] * (nd - 1)))
            count = (ctypes.c_uint64 * nd)(*([b - a] + cshape[1:]))
            lib.H5Sselect_hyperslab(s, 0, start, None, count, None)
            cshape = [b - a] + cshape[1:]; mem_space = lib.H5Screate_simple(nd, count, None)
        arr = np.empty(cshape, dtype=np.float64)
        rc = lib.H5Dread(d, _native_double(), mem_space, s, 0, arr.ctypes.data_as(ctypes.c_void_p))
        if mem_space: lib.H5Sclose(mem_space)
        lib.H5Sclose(s); lib.H5Dclose(d)
        if rc < 0: raise OSError(f"{self.path}: cannot read '{name}'")
        return arr.T

def is_hdf5(path):
    with open(path, "rb") as f: head = f.read(1024)
    return b"\x89HDF" in head[:8] or head[512:516] == b"\x89HDF" or b"MATLAB 7.3" in head[:128]

def read_variables(path, names, last=None):
    with File(path) as f: return {n: f.read(n, last=last) for n in names}
