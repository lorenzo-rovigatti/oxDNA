import argparse
import os
import time
from typing import List, Tuple, Union
import numpy as np
import zstandard as zstd
from collections import namedtuple
from oxDNA_analysis_tools.UTILS.data_structures import Configuration
from oxDNA_analysis_tools.UTILS.oat_multiprocesser import oat_multiprocesser
from oxDNA_analysis_tools.UTILS.RyeReader import (
    set_extension, CONF_EXTS,
    get_confs, describe, inbox, conf_to_str,
    _is_zstd_traj, _make_zstd_file_header
)
from oxDNA_analysis_tools.UTILS.logger import log, logger_settings

ComputeContext = namedtuple("ComputeContext",["traj_info",
                                              "top_info",
                                              "centered_ref_coords",
                                              "indexes",
                                              "no_center",
                                              "compress"])

def svd_align(ref_coords:np.ndarray, coords:np.ndarray, indexes:np.ndarray, ref_center:np.ndarray=np.array([])) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Single-value decomposition-based alignment of configurations

    Parameters:
        ref_coords (numpy.ndarray): Reference coordinates.  Should be indexed before calling this function.
        coords (numpy.ndarray): np.array containing [coordinates, a1s, a3s] for the structure to align
        indexes (np.ndarray[int]): Indexes of the atoms to be aligned in the coords array
        ref_center (numpy.ndarray): (optional) The center of mass of the reference configuration. If not provided, it will be calculated (slightly slower for many confs).

    Returns:
        Tuple[np.ndarray, np.ndarray, np.ndarray]: A tuple of the aligned coordinates (coords, a1s, a3s) for the given chunk
    """
    # Center the ref
    if len(ref_center) == 0:
        ref_center = np.mean(ref_coords, axis=0)
    av1 = ref_center
    ref_coords = ref_coords - av1

    # Center the victim 
    av2 = np.mean(coords[0][indexes], axis=0)
    coords[0] = coords[0] - av2

    # Correlation matrix
    a = np.dot(np.transpose(coords[0][indexes]), ref_coords)
    u, _, vt = np.linalg.svd(a)
    rot = np.transpose(np.dot(np.transpose(vt), np.transpose(u)))

    # Check if we have found a reflection
    if np.linalg.det(rot) < 0:
        vt[2] = -vt[2]
        rot = np.transpose(np.dot(np.transpose(vt), np.transpose(u)))
    
    # Apply transformation
    tran = av1
    return  (np.dot(coords[0], rot) + tran,
             np.dot(coords[1], rot),
             np.dot(coords[2], rot))

def compute(ctx:ComputeContext, chunk_size, chunk_id:int):
    # Victim configurations get the same inboxing treatment as the reference configuration
    confs = get_confs(ctx.top_info, ctx.traj_info, chunk_id*chunk_size, chunk_size)
    confs = [inbox(c, center=not ctx.no_center) for c in confs]
    np_coords = np.array([[c.positions, c.a1s, c.a3s] for c in confs])

    # But if we're trying to preserve the original centers, we need to store them
    if ctx.no_center:
        # That slice is: all configurations, positions, indexed particles, all dimensions
        centers = np.mean(np_coords[:,0,ctx.indexes,:], axis=1)

    # align
    for i, c in enumerate(np_coords):
        c[0], c[1], c[2] = svd_align(ctx.centered_ref_coords, c, ctx.indexes, ref_center=np.zeros(3))
        confs[i].positions = c[0]
        confs[i].a1s = c[1]
        confs[i].a3s = c[2]

    # That centered at the origin, move back if needed
    if ctx.no_center:
        for i, c in enumerate(confs):
            c.positions += centers[i]
    
    if ctx.compress:
        cctx = zstd.ZstdCompressor(level=3)
        return b''.join(cctx.compress(conf_to_str(c, include_vel=ctx.traj_info.incl_v).encode('utf-8')) for c in confs)
    else:
        return ''.join(conf_to_str(c, include_vel=ctx.traj_info.incl_v) for c in confs).encode('utf-8')

def align(traj:str, outfile:str, ncpus:int=1, indexes:Union[List[int],None]=None, ref_conf:Union[Configuration,None]=None, no_center:bool=False, compress:bool=False):
    """
        Align a trajectory to a ref_conf and print the result to a file.

        Parameters:
            traj (str) : The trajectory file name to align
            outfile (str) : The file name to write the aligned trajectory to
            ncpus (int) : (optional) How many cpus to parallelize the operation. default=1
            indexes (List[int]) : (optional) IDs of a subset of particles to consider for the alignment. default=all
            ref_conf (Configuration) : (optional) The configuration to align to. default=first conf
            no_center (bool) : (optional) Don't center the output configurations. default=False
            compress (bool) : (optional) Write a zstd-compressed trajectory. default=False

        Writes the aligned configuration to outfile
    """

    top_info, traj_info = describe(None, traj)

    if ref_conf == None:
        #read the first configuration and use it as the reference configuration for the rest
        ref_conf = get_confs(top_info, traj_info, 0, 1)[0]

    if not indexes:
        indexes = list(range(top_info.nbases))

    # Alignment is more complicated than it looks with lots of edge cases.
    # If you have a coherent structure (e.g an origami), you need to center and PBC it (default behavior of inbox)
    # If you have a diffuse simulation (e.g a solution of strands), centering is meaningless.
    # Inboxing a diffuse simulation, however, will break strands over the PBC.
    # What OAT lacks is a strand-aware inboxing, (like -pbc mol in GROMACS) (probably a good to-do)
    ref_conf = inbox(ref_conf, center=not no_center)

    # alignment requires the ref to be centered at 0.
    # Inboxing did not take the indexing into account, so here we center the indexed particles at (0, 0, 0)
    reference_coords = ref_conf.positions[indexes]
    ref_cms = np.mean(reference_coords, axis=0)
    reference_coords = reference_coords - ref_cms

    # Create a ComputeContext which defines the problem to pass to the worker processes
    ctx = ComputeContext(
        traj_info, top_info, reference_coords, indexes, no_center, compress
    )

    with open(outfile, 'wb') as f:
        if compress:
            f.write(_make_zstd_file_header(level=3))

        def callback(i, r):
            nonlocal f
            f.write(r)

        oat_multiprocesser(traj_info.nconfs, ncpus, compute, callback, ctx)

    log(f"Wrote aligned trajectory to {outfile}")
    return

def cli_parser(prog="align.py"):
    #handle commandline arguments
    parser = argparse.ArgumentParser(prog = prog, description="Aligns each frame in a trajectory to the first frame")    
    parser.add_argument('traj', type=str, nargs=1, help="The trajectory file to align")
    parser.add_argument('outfile', type=str, nargs=1, help='The name of the new trajectory file to write out')
    parser.add_argument('-p', '--parallel', metavar='num_cpus', nargs=1, type=int, dest='parallel', help="(optional) How many cores to use")
    parser.add_argument('-i', '--index', metavar='index_file', dest='index_file', nargs=1, help='Align to only a subset of particles from a space-separated list in the provided file')
    parser.add_argument('-r', '--ref', metavar='reference_structure', dest='reference_structure', nargs=1, help="Align to a provided configuration instead of the first frame.")
    parser.add_argument('-c', '--nocenter', metavar='no_center', dest='no_center', action='store_const', const=True, default=False, help="Don't center the output.  Can avoid errors caused by small boxes.")
    parser.add_argument('-z', '--compress', action='store_true', default=False, help='Write a zstd-compressed trajectory. If not set, the output format matches the input.')
    parser.add_argument('-q', '--quiet', metavar='quiet', dest='quiet', action='store_const', const=True, default=False, help="Don't print 'INFO' messages to stderr")
    return parser

def main():
    start_time = time.time()
    parser = cli_parser(os.path.basename(__file__))
    args = parser.parse_args()

    #Parse command line arguments
    logger_settings.set_quiet(args.quiet)
    traj_file = args.traj[0]
    outfile = set_extension(args.outfile[0], '.dat', keep=CONF_EXTS)
    top_info, traj_info = describe(None, traj_file)

    #-r will make it align to a provided .dat file instead of the first configuration
    if args.reference_structure:
        #read reference configuration
        _, ref_info = describe(None, args.reference_structure[0])
        ref_conf = get_confs(top_info, ref_info, 0, 1)[0]
    else:
        ref_conf = None

    # -i will use only a subset of nucleotides for alignment.
    # The index file is a space-separated list of particle IDs
    if args.index_file:
        index_file = args.index_file[0]
        with open(index_file, 'r') as f:
            indexes = f.readline().split()
            try:
                indexes = [int(i) for i in indexes]
            except:
                raise RuntimeError("The index file must be a space-seperated list of particles.  These can be generated using oxView by clicking the \"Download Selected Base List\" button")
    else: 
        indexes = []

    # -c will turn off centering
    no_center = args.no_center

    # -p sets the number of parallel processes
    if args.parallel:
        ncpus = args.parallel[0]
    else:
        ncpus = 1

    # -z forces compressed output; otherwise match the input format
    compress = args.compress or _is_zstd_traj(traj_file)

    align(traj=traj_file, outfile=outfile, ncpus=ncpus, indexes=indexes, ref_conf=ref_conf, no_center=no_center, compress=compress)

    print("--- %s seconds ---" % (time.time() - start_time))

if __name__ == '__main__':
    main()