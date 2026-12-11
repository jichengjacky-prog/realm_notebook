"""Optional, source-checked native kernel for the image's Rosetta converter.

Only shortest-path propagation moves to C++. Graph construction, distances,
atom typing, neighbor selection, geometry, and parameter writing stay in Rosetta.
This module also runs with the Python runtime inside the production image.
"""
from __future__ import print_function
from array import array
import ctypes
import hashlib
import inspect
import os
import shutil
import tempfile


REFERENCE_SHA256 = 'cc981de887c2d5e98627d8d9ae75090820245ac7a392456dd4be5a9b2efe9a70'
LIBRARY = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'native', 'librosetta_floyd.so')


def load_kernel(path=LIBRARY):
    # Keep mapped executable pages off NFS: replacing the shared library during
    # a workflow rebuild can invalidate an existing mapping on another host.
    with tempfile.NamedTemporaryFile(prefix='rosetta-floyd-', suffix='.so', dir='/tmp') as local:
        shutil.copyfile(path, local.name)
        library = ctypes.CDLL(local.name)
    kernel = library.rosetta_floyd_warshall
    kernel.argtypes = [ctypes.c_size_t, ctypes.POINTER(ctypes.c_double)]
    kernel.restype = ctypes.c_int
    return kernel


def accelerated_floyd(reference, kernel):
    def floyd_warshall(nodes, nbr, dist):
        n = len(nodes)
        if n == 0:
            return []
        if n > 4096:
            return reference(nodes, nbr, dist)
        values = array('d', [1e100]) * (n*n)
        # Match Rosetta's callback order and use its distance calculations.
        for j in range(n):
            neighbors = nbr(nodes[j])
            for i in range(n):
                if nodes[i] in neighbors:
                    values[i*n+j] = dist(nodes[i], nodes[j])
        buffer = (ctypes.c_double * (n*n)).from_buffer(values)
        if kernel(n, buffer) != 0:
            return reference(nodes, nbr, dist)
        return [values[i*n:(i+1)*n].tolist() for i in range(n)]
    return floyd_warshall


def install(namespace):
    if os.environ.get('CDPKIT_NATIVE_CONVERTER', '1').lower() in ('0', 'false', 'off'):
        return False
    try:
        reference = namespace['floyd_warshall']
        source = inspect.getsource(reference)
        if hashlib.sha256(source.encode('utf8')).hexdigest() != REFERENCE_SHA256:
            print('Native converter kernel: Python fallback (unrecognized converter function)')
            return False
        kernel = load_kernel()
    except (KeyError, OSError, IOError, TypeError, AttributeError) as error:
        print('Native converter kernel: Python fallback ({})'.format(error))
        return False
    namespace['floyd_warshall'] = accelerated_floyd(reference, kernel)
    print('Native converter kernel: C++ Floyd-Warshall')
    return True
