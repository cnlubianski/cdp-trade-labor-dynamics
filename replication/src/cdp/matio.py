"""MATLAB file access with explicit, actionable failures (no silent fallbacks)."""
import os
import numpy as np
import scipy.io as sio

class MissingInput(Exception):
    """A required input file is absent."""
    def __init__(self, path, why, remedy=""):
        super().__init__(f"{path}: {why}" + (f"  ->  {remedy}" if remedy else ""))
        self.path, self.why, self.remedy = path, why, remedy

class UnreadableInput(Exception):
    pass

def require(path, why):
    if not os.path.exists(path):
        raise MissingInput(path, f"missing ({why})", "obtain it from the authors' replication package, or set the CDP_* path in config/paths.env")
    return path

def load_mat(path, variables=None, why="required input"):
    require(path, why)
    try:
        return sio.loadmat(path, variable_names=variables, squeeze_me=False)
    except NotImplementedError:
        try:
            import h5py   # MATLAB v7.3 files are HDF5
        except ImportError:
            h5py = None
        if h5py is not None:
            out = {}
            with h5py.File(path, "r") as f:
                for k in (variables or [k for k in f.keys() if not k.startswith("#")]):
                    if k in f:
                        out[k] = np.array(f[k]).T      # HDF5 stores MATLAB arrays transposed
            return out
        try:
            from . import hdf5_lite                   # system libhdf5 through ctypes
            with hdf5_lite.File(path) as f:
                names = variables or f.keys()
                return {k: f.read(k) for k in names if k in f.keys()}
        except (ImportError, OSError) as e:
            raise UnreadableInput(
                f"{path} is a MATLAB v7.3 (HDF5) file; neither h5py nor the system libhdf5 could be used ({e}). Either `pip install h5py` "
                f"(needs network access), or in MATLAB re-save only the needed variables with "
                f"`save('out.mat','Ldyn','V','-v7')`.")

def get_Ldyn(path, var="Ldyn", why="employment path"):
    m = load_mat(path, [var], why)
    if var not in m:
        raise UnreadableInput(f"{path} has no variable '{var}'")
    L = np.asarray(m[var], dtype=float)
    if L.ndim != 3 or L.shape[:2] != (23, 50):
        raise UnreadableInput(f"{path}: '{var}' has shape {L.shape}, expected (23, 50, T)")
    return L

def build_Ldyn(series_mu, L0_initial, T=200):
    """Employment path from baseline migration matrices, exactly as in Example_1_time_varying_fundamentals.m:
       Ldyn(:,:,1)=L0;  Ldyn(:,:,t+1) = reshape( sum( series_mu(:,:,t) .* repmat(Ldyn(:,:,t)(:),1,1150) )', 23, 50 )
    i.e. L_{t+1} = mu_t' L_t with column-major (MATLAB) stacking.  Ldyn(:,:,T)=0 as in the original."""
    L0 = np.asarray(L0_initial, float).reshape(23, 50, order="F")
    L = np.zeros((23, 50, T)); L[:, :, 0] = L0
    for t in range(0, T - 1):
        v = series_mu[:, :, t].T @ L[:, :, t].reshape(1150, order="F")
        L[:, :, t + 1] = v.reshape(23, 50, order="F")
    L[:, :, T - 1] = 0
    return L
