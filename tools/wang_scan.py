"""Parameter sensitivity for the two-site interpretation of Wang Fig. 3e.
Only the Python standard library is needed. OpenCL is optional. No web runtime.
Each bit marks a delay without a predicted modification (B minus A in ps).
"""
import argparse
from array import array
from bisect import bisect_left
import csv
import ctypes as ct
from ctypes.util import find_library
import math
from pathlib import Path
import sys
import time

DELAYS = tuple(range(-10, 11, 2))
WIDTHS = (10, 11)
OFFSETS = tuple(i / 10 for i in range(-10, 11))
MIX = tuple(i / 40 for i in range(21))
SEED = tuple(range(329, 362, 2))
BARE = tuple(range(609, 642, 2))
ENERGY = tuple(range(600, 801, 5))
CROSSES = (1 << 3) | (1 << 4)
TEXT = (1 << 5) | (1 << 6) | (1 << 7)
ARM = len(ENERGY)
SITES = len(SEED)*len(BARE)
ROOT = Path(__file__).resolve().parents[1]
# The GPU computes both site scores at every sampled energy, without inversions.
# The independent reference intersects integer runs using the two energy bounds.
SOURCE = b"""
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
__kernel void scan(__global const double *weights, __global const double *axis,
                   __global uchar *out, int ne, int ns, int nb, int nm){
  const int index=get_global_id(0);
  int k=index/ne;
  const double bare=axis[k%nb]; k/=nb;
  const double seed=axis[nb+k%ns]; k/=ns;
  const double mix=axis[nb+ns+k%nm]; k/=nm;
  const double e=axis[nb+ns+nm+index%ne];
  uint mask=0;
  for (int j=0;j<11;j++){
    const double f=weights[k*12+j];
    double a=e*(1.0-f)/bare,b=e*f/seed;
    if(fmax(a+mix*b,b+mix*a)<1.0)mask|=(1u<<j);
  }
  double f=weights[k*12+11], a=400.0*(1.0-f)/bare,b=400.0*f/seed;
  int write=fmax(a+mix*b,b+mix*a)>=1.0;
  out[index]=(uchar)(write*(1+2*(mask==24u)+4*(mask==224u)));
}
"""


def fractions(width, shift):
    sigma = math.hypot(width, .2)/math.sqrt(8*math.log(2))
    return [.5*math.erfc(-(t+shift)/(sigma*math.sqrt(2))) for t in (*DELAYS, 20)]


def blocks():
    for width in WIDTHS:
        for shift in OFFSETS:
            f = fractions(width, shift)
            for mix in MIX:
                yield width, shift, mix, f


def classify_thresholds(axis, thresholds):
    """Find both exact masks on a monotone parameter axis in two searches each.

    Below a threshold the mark is absent. Thus every observed mark imposes
    a closed lower bound, and every missing mark an open upper bound.
    """
    a,b,c,d,e,f,g,h,i,j,k=thresholds
    rest=max(a,b,c,i,j,k)
    return ((bisect_left(axis,max(rest,f,g,h)),bisect_left(axis,min(d,e))),
            (bisect_left(axis,max(rest,d,e)),bisect_left(axis,min(f,g,h))))


def cpu():
    result = bytearray()
    for _, _, mix, weights in blocks():
        for seed in SEED:
            seeded=[f/seed for f in weights]
            for bare in BARE:
                bounds=[]
                for f,b in zip(weights,seeded):
                    a=(1-f)/bare
                    bounds.append(1/(a+mix*b if a>=b else b+mix*a))
                row = bytearray(ARM)
                if bounds.pop() <= 400:
                    (lo,hi),(l2,h2)=classify_thresholds(ENERGY,bounds)
                    row[:] = b'\x01' * ARM
                    if hi > lo:
                        row[lo:hi] = b'\x03' * (hi-lo)
                    if h2 > l2:
                        row[l2:h2] = b'\x05' * (h2-l2)
                result.extend(row)
    return result


def gpu(source_code=SOURCE, supplied=None):
    handle, uint, size = ct.c_void_p, ct.c_uint, ct.c_size_t
    byref, null = ct.byref, None
    if sys.platform == 'win32':
        lib = ct.WinDLL('OpenCL.dll', winmode=0x800)
    else:
        lib = ct.CDLL(find_library('OpenCL') or 'libOpenCL.so.1')
    handles = []

    def call(name, *args, create=None):
        fn = getattr(lib, 'cl'+name)
        if create:
            fn.restype = handle
            status = ct.c_int()
            obj = handle(fn(*args, byref(status)))
            rc = status.value
            if obj:
                handles.append((getattr(lib, 'clRelease'+create), obj))
        else:
            rc = fn(*args)
        if rc:
            raise RuntimeError(f'{name} failed ({rc})')
        if create:
            return obj

    platforms = uint()
    call('GetPlatformIDs', 0, null, byref(platforms))
    ps = (handle*platforms.value)()
    call('GetPlatformIDs', platforms, ps, null)
    device = None
    caps = ct.create_string_buffer(16384)
    for platform in ps:
        count = uint()
        if lib.clGetDeviceIDs(handle(platform), ct.c_uint64(4), 0, null, byref(count)) or not count.value:
            continue
        devices = (handle*count.value)()
        call('GetDeviceIDs', handle(platform), ct.c_uint64(4), count, devices, null)
        for candidate in devices:
            call('GetDeviceInfo', handle(candidate), 0x1030, size(len(caps)), caps, null)
            if b'cl_khr_fp64' in caps.value.split():
                device=handle(candidate)
                break
        if device is not None:
            break
    else:
        raise RuntimeError("No OpenCL GPU with FP64")
    call('GetDeviceInfo', device, 0x102B, size(len(caps)), caps, null)
    name = caps.value.decode()
    if supplied is None:
        weights = array('d', (f for w in WIDTHS for d in OFFSETS for f in fractions(w, d)))
        axis = array('d', (*BARE, *SEED, *MIX, *ENERGY))
        length = len(WIDTHS)*len(OFFSETS)*len(MIX)*SITES*ARM
    else:
        weights, axis, length = supplied
    result = bytearray(length)
    try:
        context = call('CreateContext', null, 1, byref(device), null, null, create='Context')
        queue = call('CreateCommandQueue', context, device, ct.c_uint64(0), create='CommandQueue')
        source = ct.c_char_p(source_code)
        program = call('CreateProgramWithSource', context, 1, byref(source), null, create='Program')
        call('BuildProgram', program, 1, byref(device), null, null, null)
        kernel = call('CreateKernel', program, b'scan', create='Kernel')
        for index, data in enumerate((weights, axis, result)):
            buf = (ct.c_ubyte*memoryview(data).nbytes).from_buffer(data)
            flags = 2 if index == 2 else 4 | 32
            mem = call('CreateBuffer', context, ct.c_uint64(flags), size(len(buf)),
                       null if index == 2 else buf, create='MemObject')
            call('SetKernelArg', kernel, index, size(ct.sizeof(handle)), byref(mem))
        for index, val in enumerate([ARM, len(SEED), len(BARE), len(MIX)], 3):
            call('SetKernelArg', kernel, index, size(4), byref(ct.c_int(val)))
        call('EnqueueNDRangeKernel', queue, kernel, 1, null, byref(size(length)), null, 0, null, null)
        call('EnqueueReadBuffer', queue, mem, 1, size(0), size(length), buf, 0, null, null)
        return name, result
    finally:
        for release, obj in reversed(handles):
            release(obj)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', choices=['auto','cpu','gpu','verify'], default='auto')
    parser.add_argument('--out', type=Path, default=ROOT/'data'/'record33-range.csv')
    args = parser.parse_args()
    result = None
    if args.backend != 'cpu':
        start = time.perf_counter()
        try:
            name, result = gpu()
            print(name, len(result), round(time.perf_counter()-start, 3), 's')
        except (OSError, RuntimeError, AttributeError) as exc:
            if args.backend != 'auto':
                raise
            print('CPU fallback:', exc)
    if result is None or args.backend == 'verify':
        start = time.perf_counter()
        ref = cpu()
        print('CPU', len(ref), round(time.perf_counter()-start, 3), 's')
        if result is not None and ref != result:
            raise RuntimeError(f"Mismatch at {sum(a!=b for a,b in zip(ref,result))} cases")
        result = ref
    lines = []
    step = SITES*ARM
    for i, (w, shift, mix, _) in enumerate(blocks()):
        segment = result[i*step:(i+1)*step]
        lines.append([w, shift, mix, step, step-segment.count(0), segment.count(3), segment.count(5)])
    with args.out.open('w', newline='', encoding='ascii') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['width_ps','shift_ps','mix','cases','positive','crosses','text'])
        writer.writerows(lines)
    print('Counts', [sum(row[i] for row in lines) for i in range(3, 7)])


if __name__ == '__main__':
    main()
