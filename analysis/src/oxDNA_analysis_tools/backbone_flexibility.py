import os
import argparse
from json import dumps
from collections import namedtuple
from oxDNA_analysis_tools.UTILS.logger import log, logger_settings
from typing import Tuple
import numpy as np
import matplotlib.pyplot as plt
from oxDNA_analysis_tools.UTILS.constants import FIG_DPI
from oxDNA_analysis_tools.UTILS.data_structures import System, TopInfo, TrajInfo
from oxDNA_analysis_tools.UTILS.oat_multiprocesser import oat_multiprocesser
from oxDNA_analysis_tools.UTILS.RyeReader import get_confs, describe, strand_describe, set_extension, PLOT_EXTS

import time
start_time = time.time()

ComputeContext = namedtuple("ComputeContext",["traj_info",
                                              "top_info",
                                              "system"])

def rad2degree(angle:float) -> float:
    """
    Convert radians to degrees

    Parameters:
        angle (float): angle in radians

    Returns:
        angle (float): angle in degrees
    """
    return (angle * 180 / np.pi)

def compute(ctx:ComputeContext, chunk_size:int, chunk_id:int):
    torsions = np.zeros(ctx.top_info.nbases-(2*len(ctx.system.strands)))
    dihedrals = np.zeros(ctx.top_info.nbases-(3*len(ctx.system.strands)))

    confs = get_confs(ctx.top_info, ctx.traj_info, chunk_id*chunk_size, chunk_size)
    for conf in confs:
        for i, strand in enumerate(ctx.system):
            for j, n in enumerate(strand):
                if j == 0:
                    back3 = conf.positions[n.id]
                    continue
                #store second nucleotide
                if j == 1:
                    back2 = conf.positions[n.id]
                    continue
                #store third nucleotide and calculate first torsion
                if j == 2:
                    back1 = conf.positions[n.id]
                    A = back2 - back3
                    B = back2 - back1
                    torsions[n.id-(2*(i+1))] += rad2degree(
                        np.arccos((np.dot(A, B))/(np.linalg.norm(A)*np.linalg.norm(B))))
                    continue

                #actually begin the loop of calculating torsions and dihedrals
                curr = conf.positions[n.id]
                A = back3 - back2
                B = back2 - back1
                C = back1 - curr

                #get torsion angle
                torsions[n.id-(2*(i+1))] += rad2degree(
                    np.arccos((np.dot(B, -C))/(np.linalg.norm(B)*np.linalg.norm(-C))))

                #get dihedral angle
                n1 = np.cross(A, B)
                n2 = np.cross(B, C)
                dihedrals[n.id-(3*(i+1))] += rad2degree(
                    np.arccos(np.linalg.norm(np.dot(n1, n2)) / (np.linalg.norm(n1)*np.linalg.norm(n2))))
                back3 = back2
                back2 = back1
                back1 = curr

    return(torsions, dihedrals)

def backbone_flexibility(traj_info:TrajInfo, top_info:TopInfo,system:System, ncpus=1) -> Tuple[np.ndarray, np.ndarray]: 
    '''
        Calculate backbone flexibility of a trajectory.

        Parameters:
            traj_info (TrajInfo): Trajectory information
            top_info (TopInfo): Topology information
            system (System): System information
            ncpus (int): (optional) Number of CPUs to use

        Returns:
            Tuple[np.ndarray, np.ndarray]:
            | Torsion angles
            | Dihedral angles

    '''
    # Create a ComputeContext which defines the problem to pass to the worker processes 
    ctx = ComputeContext(traj_info, top_info, system)

    # Allocate memory to store the results
    torsions = np.zeros(ctx.top_info.nbases-(2*len(system.strands)))
    dihedrals = np.zeros(ctx.top_info.nbases-(3*len(system.strands)))
    def callback(i, r):
        nonlocal torsions, dihedrals
        t, d = r
        torsions += t
        dihedrals += d

    oat_multiprocesser(traj_info.nconfs, ncpus, compute, callback, ctx)

    torsions /= traj_info.nconfs
    dihedrals /= traj_info.nconfs

    return (torsions, dihedrals)

def cli_parser(prog="backbone_flexibility.py"):
    parser = argparse.ArgumentParser(prog = prog, description="Computes the deviations in the backbone torsion angles")
    parser.add_argument('topology', type=str, nargs=1, help="The topology file associated with the trajectory file")
    parser.add_argument('trajectory', type=str, nargs=1, help='the trajectory file you wish to analyze')
    parser.add_argument('-p', '--parallel', metavar='num_cpus', nargs=1, type=int, dest='parallel', help="(optional) How many cores to use")
    parser.add_argument('-o', '--output', metavar='output_file', nargs=1, type=str, dest='output', help="(optional) The name of the file to write the graph to")
    parser.add_argument('-d', '--data', metavar='data_file', nargs=1, type=str, dest='data', help="(optional) The name of the file to write the data to")
    parser.add_argument('-q', '--quiet', metavar='quiet', dest='quiet', action='store_const', const=True, default=False, help="Don't print 'INFO' messages to stderr")
    return parser

def main():
    parser = cli_parser(os.path.basename(__file__))
    args = parser.parse_args()
    
    logger_settings.set_quiet(args.quiet)

    #run system checks
    from oxDNA_analysis_tools.config import check
    check(["python", "numpy", "matplotlib"])

    top_file  = args.topology[0]
    traj_file = args.trajectory[0]
    top_info, traj_info = describe(top_file, traj_file)

    system, monomers = strand_describe(top_file)

    if args.parallel:
        ncpus = args.parallel[0]
    else:
        ncpus = 1

    torsions, dihedrals = backbone_flexibility(traj_info, top_info, system, ncpus)

    torsions = torsions.tolist()
    dihedrals = dihedrals.tolist()

    if args.output:
        out = set_extension(args.output[0], '.png', keep=PLOT_EXTS)
    else:
        out = "ramachandran.png"
        log("No output file specified, writing to {}".format(out))

    fig, ax = plt.subplots()
    ax.scatter(torsions[len(system.strands):], dihedrals)
    ax.set_xlabel("torsion_angle")
    ax.set_ylabel("dihedral_angle")
    fig.tight_layout()
    fig.savefig(out, dpi=FIG_DPI)
    plt.close(fig)
    log("Wrote plot to {}".format(out))

    if args.data:
        out = set_extension(args.data[0], '.json')
        with open(out, "w") as f:
            f.write(dumps({
                "torsions": torsions,
                "dihedrals": dihedrals
            }))
        log("Wrote angle data to {}".format(out))

    # Maybe some sort of overlay file?  Hard to do since there is 2*nstrands fewer torsions than particles.

    print("--- %s seconds ---" % (time.time() - start_time))

if __name__ == '__main__':
    main()