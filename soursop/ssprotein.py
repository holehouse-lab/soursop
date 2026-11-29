##     _____  ____  _    _ _____   _____  ____  _____
##   / ____|/ __ \| |  | |  __ \ / ____|/ __ \|  __ \
##  | (___ | |  | | |  | | |__) | (___ | |  | | |__) |
##   \___ \| |  | | |  | |  _  / \___ \| |  | |  ___/
##   ____) | |__| | |__| | | \ \ ____) | |__| | |
##  |_____/ \____/ \____/|_|  \_\_____/ \____/|_|

## Alex Holehouse (Pappu Lab and Holehouse Lab) and Jared Lalmansingh (Pappu lab)
## Simulation analysis package
## Copyright 2014 - 2026
##

import numbers
import mdtraj as md
import numpy as np
from itertools import combinations
from scipy.special import expit
from scipy.spatial import ConvexHull

try:
    from scipy.spatial import QhullError
except ImportError:  # scipy < 1.8 only exposes it from the private module
    from scipy.spatial.qhull import QhullError
from scipy.spatial.distance import squareform
from .configs import DEBUGGING
from .ssdata import (
    THREE_TO_ONE,
    DEFAULT_SIDECHAIN_VECTOR_ATOMS,
    ALL_VALID_RESIDUE_NAMES,
    CG_FORCEFIELDS,
    get_cg_bead_sigmas,
    normalize_residue_name,
)
from .ssexceptions import SSException, SSWarning
from . import ssmutualinformation, ssio, sstools, sspolymer, ssutils
# from .sstrajectory import SSTrajectory

from ._internal_data import BBSEG2

import scipy.cluster.hierarchy


# Placeholder element symbols used to give each residue type its own bead radius
# in the coarse-grained SASA calculation.
#
# mdtraj's shrake_rupley() looks its per-atom radii up by atom.element.symbol -
# NOT by atom name - so the only way to hand it a per-residue-type radius is to
# give each residue type a distinct element in a throwaway copy of the topology
# and then override that element's radius via change_radii. Note that a
# name-keyed change_radii dict is silently ignored by mdtraj rather than
# raising, so this indirection is load-bearing.
#
# These are all real elements already present in mdtraj's radius table (so
# change_radii just overrides a known key) and none of them can occur in a
# coarse-grained biomolecular trajectory. Every bead in the throwaway topology
# is reassigned, so no original element survives to collide with them.
_CG_SASA_PLACEHOLDER_ELEMENTS = (
    "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy",
    "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "Re", "Os", "Ir",
    "Pt", "Au", "Hg", "Tl", "Ac", "Th", "Pa", "Np", "Pu", "Am",
    "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db",
)  # fmt: skip


def _readonly(array):
    """Mark a cached numpy array read-only and return it.

    Several SSProtein caches hand arrays back by reference; a caller that
    modified one in place (``com -= com.mean(axis=0)``) used to corrupt every
    later analysis on the object. Read-only arrays turn that into an
    immediate ``ValueError`` instead.
    """
    array.flags.writeable = False
    return array


# Atoms that mdtraj's 'backbone' selector (N, CA, C, O only) leaves in the
# 'sidechain' bucket but that belong to the backbone for the purposes of the
# SASA decomposition: the backbone hydrogens, the N-terminal amine hydrogens
# and the C-terminal carboxylate oxygens under their common force-field names.
_BACKBONE_EXTRA_ATOM_NAMES = (
    "H", "HA", "HA2", "HA3", "H1", "H2", "H3", "HN",
    "OXT", "1OXT", "2OXT", "OT1", "OT2", "OC1", "OC2",
)  # fmt: skip


## Order of standard args:
## 1. stride
## 2. weights
#  3. verbose
##
##


class SSProtein:
    ## >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    ##
    ## A note for the code:
    ## As of version 0.1.3 we assume that for each protein the first residue resid
    ## will ALWAYS index from 0 onwards. This is explicitly checked in SSTrajectory where
    ## SSProtein objects are built. This is a change from prior versions were an offset
    ## backend was built to give the illusion of resid = 0 indexinging, while on the
    ## level of the underlying mdtraj topology object this was not a given. In MDTraj
    ## 1.9.5 this has been resolved, allowing the codebase to become substantially
    ## simpler.
    ##
    ## >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    # ........................................................................
    #
    def __init__(
        self, traj, debug=DEBUGGING, check_one_bead_per_residue=True, swan=None
    ):
        """SSProtein objects are initialized with a trajectory subset that
        contains only the atoms a specific, single protein. This means that a
        SSProtein object allows operations to performed on a single protein. A
        single trajectory may have multiple proteins in it.

        Indexing with a protein object assumes that the protein is indexed from
        0 to `n`, `n` is the number of residues.

        **This is an important idea to emphasize - it means that you (the user)
        will need to determine the correct residue index for a region of interest
        being examined. The region will NOT (necessarily) correspond to the
        residue index in the PDB file used.**

        To make this easier the function ``SSProtein.print_residues()`` will
        print the mapping of residue index to residue name and residue number.

        To re-iterate:

        **Residue number is the number of the residue in the PDB file.**

        Residue index is the index value associated with a residue in a specific
        protein and will always begin from 0 - note this will include the peptide
        caps (ACE/NME) if present.

        Initialize a SSProtein object instance using trajectory information.

        Parameters
        ----------
        traj: `mdtraj.Trajectory` or `sstrajectory.SSTrajectory`
            The trajectory of one protein: an ``mdtraj.Trajectory`` holding
            only that protein's atoms (which is what ``SSTrajectory`` passes
            in for each chain), or an ``SSTrajectory``, whose whole
            underlying trajectory is then treated as a single protein.

        debug: bool {False}
            If set to `True` the code will print out debug messages to the
            screen. This is useful for debugging purposes.

        check_one_bead_per_residue: bool {True}
            If set to `True` the code will check to see if this passed trajectory
            makes sense as a 1 bead per residue (number of atoms = number of amino
            acids) and if yes initialize accordingly.

        swan: bool or None {None}
            If set to `True` this protein is treated as a two-bead (CA
            backbone / CB sidechain) coarse-grained model. This switches
            sidechain-vector analyses to use the CA->CB vector for every residue
            and secondary-structure analysis to use CA/CB idealized-helix and
            idealized-beta geometry (since these models lack the N/C/O backbone atoms
            that DSSP and backbone dihedrals require). ``None`` (default)
            auto-detects: an ``SSTrajectory`` passes on its own
            ``swan_trajectory`` flag, and an mdtraj trajectory is tested with
            :func:`soursop.ssutils.is_swan_topology`. Prior to 2.0.6 the
            default was ``False``, so an ``SSProtein`` built directly on a
            two-bead model silently ran DSSP on a chain with no backbone and
            reported it as 100% coil.

        """

        # This is necessary to support sstrajectory.Trajectory as well as the default `mdtraj`.
        # note that this is not super elegant - we'd rather use isinstance(), but this would
        # neceisstate a circular import which is not great so
        if str(type(traj)) == "<class 'soursop.sstrajectory.SSTrajectory'>":
            self.traj = traj.traj
            self.topology = traj.traj.topology
            if swan is None:
                swan = traj.swan_trajectory

        elif isinstance(traj, md.core.trajectory.Trajectory):
            # set the trajectory object for easy access
            self.traj = traj
            self.topology = traj.topology
        else:
            raise RuntimeError(
                "The argument passed as `traj` is not a supported Trajectory object. Please use an mdtraj or SSTrajectory object."
            )

        if debug:
            ssio.debug_message("Creating protein")
            residues_strings = list()
            for r in self.topology.chain(0).residues:
                residues_strings.append(str(r))
            r_string = "-".join(residues_strings)
            ssio.debug_message(
                f"Residue string from residues in self.topology.chain(0).residues: {r_string}"
            )

            # delete the vaiable to avoid any possible introduction of this var into the namespace
            del r_string

        # initialze various protein-centric data
        self.__num_residues = sum(1 for _ in self.topology.residues)

        # remember the constructor's CG-detection preference so that
        # reset_cache() can reproduce an identical initialization later
        self.__check_one_bead_per_residue = check_one_bead_per_residue

        # remember whether this is a two-bead (CA/CB) coarse-grained model.
        # two-bead coarse-grained proteins are NOT one-bead-per-residue (they carry a CB for every
        # non-glycine residue), so they flow through the normal all-atom
        # initialization path; this flag only switches the behaviour of
        # sidechain-vector and secondary-structure analyses.
        if swan is None:
            swan = ssutils.is_swan_topology(self.topology)
        self.__swan = bool(swan)

        # default coarse-grained force field used by the SASA calculation on
        # one-bead-per-residue chains. Set here (and NOT in
        # __initialize_memoization_and_topology) so reset_cache() discards the
        # cached SASA values but keeps the user's choice of model.
        self.__cg_forcefield = None

        ## DEVELOPMENT NOTES
        # Everything set up by __initialize_memoization_and_topology() is the
        # state that reset_cache() discards and rebuilds.
        self.__initialize_memoization_and_topology()

        # Almost every per-residue analysis is anchored on CA atoms (they
        # define which residues are "real" and which are caps). A topology
        # with none (e.g. Martini-style BB/SC1 bead names) loads, but then
        # fails later with confusing errors, so say so up front.
        if len(self.__resid_with_CA) == 0:
            SSWarning(
                f"This protein ({self.n_residues} residues) has no atoms named CA. SOURSOP identifies residues, caps and one-bead coarse-grained beads by their CA atom, so most per-residue analyses will fail; only whole-chain properties such as the radius of gyration are meaningful. If this is a coarse-grained model, rename the backbone bead to CA."
            )

    # <><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>
    #
    # IMPORTANT FUNCTION - enables the user to manually override stored
    def reset_cache(self):
        """Clear every value the SSProtein has memoised so far.

        Many SSProtein methods cache their first-call result (sequences, atom
        index tables, per-residue centres of mass, SASA results, dihedral
        angles). This method discards those caches and re-initialises the
        ``resid_with_CA`` / cap flags from the underlying topology. It is
        rarely necessary in normal use; reach for it if you have mutated the
        trajectory in-place and need the SSProtein to re-derive its tables,
        or if you are profiling cold-vs-warm performance.

        Returns
        -------
        None

        Example
        -------
        >>> protein.get_radius_of_gyration()    # first call: populates caches
        >>> protein.reset_cache()               # discard all cached values
        >>> protein.get_radius_of_gyration()    # cold-cache call again
        """

        self.__initialize_memoization_and_topology()

    # <><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>
    #
    def __initialize_memoization_and_topology(self):
        """Initialize (or re-initialize) every memoised lookup table and the
        topology-derived CA / cap state.

        Called once from ``__init__`` and again by ``reset_cache()``; routing
        both through this single method guarantees a freshly-constructed
        object and a reset object are in an identical state (previously
        ``reset_cache`` forced ``__cg_onechain`` to False, silently changing
        behaviour for coarse-grained chains).

        Returns
        -------
        None
        """

        # re-read the topology-derived counts so reset_cache() picks up a
        # trajectory that was modified in place (e.g. atom_slice(inplace=True))
        self.topology = self.traj.topology
        self.__num_residues = sum(1 for _ in self.topology.residues)

        # empty values populated on demand by functions that drive local memoization
        self.__amino_acids_3LTR = None
        self.__amino_acids_1LTR = None
        self.__residue_index_list = None
        self.__CA_residue_atom = {}
        self.__residue_atom_table = {}
        self.__residue_COM = {}
        self.__residue_atom_COM = {}
        self.__SASA_saved = {}
        self.__cg_sasa_topology = {}  # per-forcefield SASA topologies (CG chains)
        self.__all_angles = {}  # different dihedral (backbone and sidechain) angles
        self.__selection_cache = {}  # (R1, R2, backbone, heavy) -> atom indices

        # determine whether __cg_onechain can be set True. This ONLY serves to
        # dramatically speed up initialization but has no effect beyond that.
        if self.__check_one_bead_per_residue is True:
            self.__cg_onechain = self.__check_cg_onebead()
        else:
            self.__cg_onechain = False

        # build the list of resids that have a CA atom
        self.__resid_with_CA = self.__get_resid_with_CA()

        # caps are inferred from resid 0 / the last resid lacking a CA
        self.__ncap = 0 not in self.resid_with_CA
        self.__ccap = (self.n_residues - 1) not in self.resid_with_CA

    # <><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>
    #
    # Properties

    @property
    def resid_with_CA(self):
        """Resids of residues that have a CA (alpha-carbon) atom.

        ACE and NME capping residues, water, ions, and any non-standard
        residue without a CA are excluded. Use this whenever you need to
        iterate over "real" residues and not the cap pseudo-residues.

        Returns
        -------
        list of int
            Resids (0-indexed) of residues with a CA atom, in ascending order.

        Example
        -------
        >>> protein.resid_with_CA
        [1, 2, 3, ..., 92]   # ctl9_AA has ACE at 0 and NME at 93
        """
        # a copy, so a caller modifying the list cannot corrupt every later
        # analysis on this object
        return list(self.__resid_with_CA)

    @property
    def ncap(self):
        """True if an N-terminal capping residue (e.g. ACE) is present.

        Inferred from whether resid 0 has a CA atom: if it does not, a cap is
        assumed to occupy resid 0.

        Returns
        -------
        bool
            True if an N-terminal cap is present, False otherwise.

        Example
        -------
        >>> protein.ncap
        True
        """
        return self.__ncap

    @property
    def ccap(self):
        """True if a C-terminal capping residue (e.g. NME) is present.

        Inferred from whether the last resid has a CA atom: if it does not, a
        cap is assumed to occupy that resid.

        Returns
        -------
        bool
            True if a C-terminal cap is present, False otherwise.

        Example
        -------
        >>> protein.ccap
        True
        """

        return self.__ccap

    @property
    def is_swan(self):
        """True if this protein is a two-bead (CA/CB) coarse-grained model.

        When True, sidechain-vector analyses use the CA->CB vector for every
        residue and secondary structure is assigned from CA/CB idealized
        geometry rather than DSSP / backbone dihedrals (which these models lack the
        atoms for).

        Returns
        -------
        bool

        Example
        -------
        >>> protein.is_swan
        True
        """
        return self.__swan

    @property
    def is_coarse_grained(self):
        """True if this protein is a one-bead-per-residue coarse-grained chain.

        These are the single-site models (Mpipi, HPS, KH and friends) where
        every residue is represented by exactly one bead, written out as a
        ``CA`` atom. Detected on construction by comparing the atom count with
        the residue count.

        Note this is *not* the same as :attr:`is_swan`, which flags the
        two-bead (CA/CB) representation - those chains carry a CB for every
        non-glycine residue and so take the all-atom code paths.

        Returns
        -------
        bool

        Example
        -------
        >>> protein.is_coarse_grained
        True
        """
        return self.__cg_onechain

    @property
    def cg_forcefield(self):
        """Default coarse-grained force field used for SASA on CG chains.

        One-bead-per-residue models write every bead as a carbon ``CA`` atom,
        so mdtraj would otherwise give a glycine and a tryptophan bead the same
        1.7 Angstrom radius. Setting this property tells the SASA routines
        which model's bead sizes to use; it can be overridden on any individual
        call with the ``forcefield`` keyword.

        Must be one of ``ssdata.CG_FORCEFIELDS``, or ``None`` to clear it.
        Setting it does not affect all-atom chains (passing a force field to
        an all-atom SASA call raises).

        Returns
        -------
        str or None

        Raises
        ------
        SSException
            If set to something other than ``None`` or a valid force-field slug.

        Example
        -------
        >>> protein.cg_forcefield = 'mpipi-gg'
        >>> protein.get_all_SASA(stride=1)     # now uses Mpipi-GG bead sizes
        """
        return self.__cg_forcefield

    @cg_forcefield.setter
    def cg_forcefield(self, forcefield):
        if forcefield is None:
            self.__cg_forcefield = None
            return

        self.__cg_forcefield = self.__validate_cg_forcefield(forcefield)

    @property
    def n_frames(self):
        """Number of frames in the underlying mdtraj trajectory.

        Returns
        -------
        int
            Total frame count of the simulation trajectory.

        Example
        -------
        >>> protein.n_frames
        1000
        """

        return self.traj.n_frames

    @property
    def n_residues(self):
        """Number of residues in the protein, including any cap residues.

        Returns
        -------
        int
            Total residue count, counting ACE / NME caps if present.

        Example
        -------
        >>> protein.n_residues
        94
        """

        return self.__num_residues

    @property
    def residue_index_list(self):
        """All resids associated with this protein, extracted from the topology.

        As of v0.1.3 the list always starts at 0 and increments by one up to
        ``n_residues - 1``. It is extracted live from the underlying
        ``mdtraj.topology`` (and then cached) so it is useful as a
        ground-truth reference when debugging residue-index issues.

        Returns
        -------
        list of int
            Resids in ascending order; length equals ``n_residues``.

        Example
        -------
        >>> protein.residue_index_list[:5]
        [0, 1, 2, 3, 4]
        """

        if self.__residue_index_list is None:
            reslist = []
            for res in self.topology.residues:
                reslist.append(res.index)

            self.__residue_index_list = reslist
        return list(self.__residue_index_list)

    @property
    def unitcell(self):
        """Unit cell box lengths of the first frame, in Angstroms.

        SOURSOP follows the convention of reporting distances in Angstroms, so
        the values stored by mdtraj (which are in nanometres) are multiplied
        by 10 here. Raises ``TypeError`` if the trajectory has no recorded
        periodic box (some coarse-grained runs).

        Returns
        -------
        np.ndarray
            Array of shape (3,) giving the box lengths along x, y, z in
            Angstroms.

        Example
        -------
        >>> protein.unitcell
        array([60.0, 60.0, 60.0])
        """
        return self.traj.unitcell_lengths[0] * 10

    def __repr__(self):
        return f"SSProtein ({hex(id(self))}): {self.n_residues} res and {self.n_frames} frames"

    def __len__(self):
        # Edited to mimic the behavior of `mdtraj` trajectory objects.
        # Originally: `return (self.n_residues, self.n_frames)`
        return self.n_frames

    def length(self):
        """Return a ``(n_residues, n_frames)`` tuple summarising the protein.

        Convenience method that preserves the historic behaviour of
        ``__len__`` from before SOURSOP switched its ``len(protein)``
        semantics to match mdtraj (frame count only).

        Returns
        -------
        tuple of (int, int)
            ``(n_residues, n_frames)`` — number of residues including caps,
            and number of trajectory frames.

        Example
        -------
        >>> protein.length()
        (94, 1000)
        """
        return (self.n_residues, self.n_frames)

    # ........................................................................
    #
    def __check_weights(self, weights, stride=1, etol=0.0000001):
        """Validate a frame-weights vector before it is used in averaging.

        Thin instance-level wrapper around
        :func:`soursop.ssutils.validate_weights` (the single shared
        validator). Ensures the weights are a finite numeric vector with
        one weight per frame, every element in ``[0, 1]``, and a sum of 1
        within ``etol``. When ``stride > 1`` the vector is subsampled and
        renormalised so the strided weighted average is still a proper
        expectation. Type-cast to ``np.float64`` for downstream use.

        Parameters
        ----------
        weights : array_like or False
            Per-frame weights. The literal value ``False`` is treated as
            "no weights" and returned unchanged.
        stride : int, optional
            Stepsize used while iterating across frames. If ``> 1`` a
            warning is emitted and the strided slice of the weights is
            returned (since strided weighting is rarely what you want).
            Default 1.
        etol : float, optional
            Tolerance for the ``|sum(weights) - 1| < etol`` check.
            Default ``1e-7``.

        Returns
        -------
        np.ndarray or False
            * ``False`` if the input was ``False`` (no weights).
            * Otherwise a ``np.float64`` array of length
              ``ceil(n_frames / stride)``.
        """

        return ssutils.validate_weights(
            weights, self.n_frames, stride=stride, etol=etol
        )

    # ........................................................................
    #
    def __get_first_and_last(self, R1, R2, withCA=False):
        """Resolve a possibly-``None`` ``(R1, R2)`` pair into a valid residue range.

        Handles three things in one place:

        * Defaults: ``R1=None`` becomes the first residue (or first CA
          residue if ``withCA``); ``R2=None`` becomes the last.
        * Cap-awareness: when ``withCA=True`` the range is shrunk by one
          on each cap-bearing end.
        * Validation: out-of-range or boolean inputs raise SSException;
          ``R1 > R2`` is silently swapped.

        Parameters
        ----------
        R1, R2 : int or None
            Inclusive endpoints of the residue range. ``None`` means
            "use the chain endpoint".
        withCA : bool, optional
            If True, restrict default endpoints to CA-bearing residues
            (i.e. exclude ACE / NME caps). Default False.

        Returns
        -------
        tuple of (int, int, str)
            ``(R1, R2, selection_string)`` where the third element is an
            mdtraj-compatible ``"resid R1 to R2"`` string that can be
            handed directly to ``topology.select``.

        Raises
        ------
        SSException
            If ``R1`` / ``R2`` are booleans (deprecated), if either is
            negative, or if either exceeds ``n_residues - 1``.
        """

        # this is a defensive sanity check to revert a potentially bug-causing
        # flexibility in a previous version of the code
        if isinstance(R1, bool) or isinstance(R2, bool):
            raise SSException(
                "Deprecation error: Prior to 0.1.9x versions __get_first_and_last() could take boolean values for R1 and R2. Starting with 0.2.0 it can only take integers and None. This message reflects a bug in SOURSOP, please contact Alex directly or raise an issue on GitHub"
            )

        # a float endpoint used to reach the mdtraj selection string, where
        # "resid 2.5 to 10" silently means residues 3-10
        for label, value in (("R1", R1), ("R2", R2)):
            if value is not None and not isinstance(value, numbers.Integral):
                raise SSException(
                    f"{label} must be an integer residue index (or None); received {value!r}"
                )

        # first define as if we're starting from first and last residue with/without caps
        if R1 is None:
            R1 = 0
            if withCA:
                if self.ncap:
                    R1 = 1

        if R2 is None:
            R2 = self.n_residues - 1
            if withCA:
                if self.ccap:
                    R2 = self.n_residues - 2

        # finally flip around if R1 is larger than R2
        if R1 > R2:
            tmp = R2
            R2 = R1
            R1 = tmp

        if R1 < 0:
            raise SSException("ERROR: Requested a residue index (resid) less than 0")

        if R2 >= self.n_residues:
            raise SSException(
                f"ERROR: This protein only has {self.n_residues:d} residues, SO valid indices for selection are between 0 and {self.n_residues - 1:d}, yet [{R2}] was passed to function."
            )

        return (R1, R2, f"resid {R1} to {R2}")

    # ........................................................................
    #
    def __check_CA_endpoints(self, R1, R2, function_name):
        """Raise if either endpoint of a CA-based region lacks a CA atom.

        The internal-scaling family excludes ACE/NME caps by default, but an
        explicit cap endpoint used to slip through: in COM mode the cap's
        centre of mass silently entered the profile (shifting every
        separation by one), while CA mode raised an error that blamed "R1"
        whatever the endpoint was.

        Parameters
        ----------
        R1, R2 : int
            Resolved (validated) region endpoints.
        function_name : str
            Name of the calling method, used in the error message.

        Returns
        -------
        None

        Raises
        ------
        SSException
            If ``R1`` or ``R2`` is not a CA-bearing residue.
        """
        if len(self.__resid_with_CA) == 0:
            raise SSException(
                f"{function_name}(): this protein has no CA-bearing residues"
            )
        ca_set = set(self.__resid_with_CA)
        for label, endpoint in (("R1", R1), ("R2", R2)):
            if endpoint not in ca_set:
                raise SSException(
                    f"{function_name}(): {label}={endpoint} is not a CA-bearing residue (it is probably an ACE/NME-style cap). Caps are excluded from this analysis, so choose endpoints between {self.__resid_with_CA[0]} and {self.__resid_with_CA[-1]}."
                )

    # ........................................................................
    #
    def __check_stride(self, stride):
        """Checks that a passed stride value doesn't break everything. Returns
        `None` or raises a `SSException`.

        Parameters
        ----------

        stride: int
            The non-zero number of steps to perform while iterating across a
            trajectory.

        Raises
        ------
        SSException
            When the stride is larger than the number of available frames in the
            trajectory, or less than 1.
        """
        # shared validator: integer (numpy integers included, bools excluded),
        # at least 1 and at most n_frames. A float stride used to be silently
        # truncated on some paths and to raise a bare TypeError on others.
        ssutils.validate_stride(stride, self.n_frames)

    # ........................................................................
    #
    def __check_single_residue(self, R1):
        """Internal function that checks that a single residue provided makes
        sense in the context of this protein.

        Returns `None` or raises a `SSException`.

        Parameters
        ----------
        R1: int
            The resid (`int`) of the residue to be  checked and validated.

        Raises
        ------
        SSException
            When the residue ID is greater than the chain length, or when
            the distances explored are greater than the chain size.
        """

        # a float resid used to pass the range check and then select no atoms
        # in mdtraj (so e.g. a whole-residue COM came back as the origin)
        if not isinstance(R1, numbers.Integral) or isinstance(R1, bool):
            raise SSException(f"A residue index must be an integer; received {R1!r}")

        if R1 < 0:
            raise SSException(
                f"Trying to use a negative residue index [residue index = {R1}]"
            )

        if R1 >= self.n_residues:
            raise SSException(
                f"Trying to use a residue ID greater than the chain length [residue index = {R1}, chain length = {self.n_residues}] "
            )

    # ........................................................................
    #
    def __check_cg_onebead(self):
        """Internal function that checks if the chain is a single chain and
        coarse grained (1 bead per residue).

        Returns
        --------------
        bool
            Returns True if the chain is a single chain and coarse grained
            (1 bead per residue), False otherwise.
        """

        # the only condition in which we have a single chain and coarse grained
        # is if the number of residues is equal to the number of atoms.
        # Use the already-computed residue count rather than building the
        # one-letter sequence: the latter raises KeyError on non-standard
        # residue names and would crash construction of CG/non-standard chains.
        return self.traj.n_atoms == self.__num_residues

    # ........................................................................
    #
    @staticmethod
    def __validate_cg_forcefield(forcefield):
        """Internal function that validates a coarse-grained force-field slug.

        Parameters
        ----------
        forcefield : str
            The slug to validate.

        Returns
        -------
        str
            The validated slug (returned unchanged).

        Raises
        ------
        SSException
            If the slug is not one of ``ssdata.CG_FORCEFIELDS``.
        """

        if forcefield not in CG_FORCEFIELDS:
            raise SSException(
                f"Unknown coarse-grained force field '{forcefield}'. Valid options are: "
                f"{', '.join(CG_FORCEFIELDS)}"
            )

        return forcefield

    # ........................................................................
    #
    def __build_cg_sasa_trajectory(self, target, forcefield):
        """Internal function that builds a SASA-ready view of a CG trajectory.

        One-bead-per-residue models write every bead as a carbon ``CA`` atom, so
        mdtraj's Shrake-Rupley would give every residue the same 1.7 Angstrom
        van der Waals radius. mdtraj lets you override radii via ``change_radii``,
        but that dictionary is keyed on ``atom.element.symbol`` - **not** on the
        atom name - and a name-keyed dictionary is silently ignored rather than
        rejected.

        This function therefore returns a throwaway trajectory in which every
        residue type carries its own (placeholder) element, together with the
        matching ``change_radii`` dictionary mapping those placeholder elements
        onto the force field's bead radii. Bead radius is ``sigma/2``, because
        the tabulated sigma is the diagonal pair sigma - i.e. the bead diameter.

        The caller's topology is never touched (``topology.copy()`` produces
        fresh ``Atom`` objects) and the coordinate array is shared rather than
        copied, so this is cheap. The built topology is memoised per force field.

        Parameters
        ----------
        target : mdtraj.Trajectory
            The (possibly strided) trajectory SASA is to be computed on.

        forcefield : str
            A validated coarse-grained force-field slug.

        Returns
        -------
        tuple
            ``(trajectory, change_radii)`` where ``trajectory`` is an
            ``mdtraj.Trajectory`` sharing ``target``'s coordinates and
            ``change_radii`` maps placeholder element symbols to bead radii in
            nanometers (mdtraj's units).

        Raises
        ------
        SSException
            If a residue in the chain has no bead size in the force field's
            table, or if the chain has more residue types than there are
            placeholder elements available.
        """

        sigmas = get_cg_bead_sigmas(forcefield)

        # distinct residue names, in the order they first appear (deterministic)
        residue_names = list(dict.fromkeys(r.name for r in self.topology.residues))

        missing = [r for r in residue_names if r not in sigmas]
        if len(missing) > 0:
            raise SSException(
                f"Cannot compute coarse-grained SASA with force field '{forcefield}': "
                f"no bead size is defined for residue type(s) {', '.join(sorted(missing))}. "
                f"The force field defines bead sizes for: {', '.join(sorted(sigmas))}"
            )

        if len(residue_names) > len(_CG_SASA_PLACEHOLDER_ELEMENTS):
            raise SSException(
                f"Cannot compute coarse-grained SASA: this chain contains "
                f"{len(residue_names)} distinct residue types but only "
                f"{len(_CG_SASA_PLACEHOLDER_ELEMENTS)} placeholder elements are available"
            )

        # map each residue type onto its own placeholder element
        element_for_residue = dict(
            zip(residue_names, _CG_SASA_PLACEHOLDER_ELEMENTS[: len(residue_names)])
        )

        # 0.5 * 0.1 = sigma (a diameter, in Angstroms) -> radius in nanometers
        change_radii = {element_for_residue[r]: 0.05 * sigmas[r] for r in residue_names}

        # building the topology is O(n_atoms) and independent of the stride, so
        # memoise it per force field
        if forcefield not in self.__cg_sasa_topology:
            topology = self.topology.copy()

            for atom in topology.atoms:
                resname = atom.residue.name
                atom.element = md.core.element.Element.getBySymbol(
                    element_for_residue[resname]
                )

                # purely cosmetic, but makes the throwaway topology
                # self-describing if it is ever inspected while debugging
                atom.name = f"CA-{resname}"

            self.__cg_sasa_topology[forcefield] = topology

        cg_traj = md.Trajectory(
            target.xyz,
            self.__cg_sasa_topology[forcefield],
            time=target.time,
            unitcell_lengths=target.unitcell_lengths,
            unitcell_angles=target.unitcell_angles,
        )

        return (cg_traj, change_radii)

    # ........................................................................
    #
    def __check_contains_CA(self, R1):
        """Function which checks if residue R1 contains an alpha carbon (CA)
        atom.

        Returns `None` or raises a `SSException`.

        Parameters
        ----------
        R1: int
            The resid to be checked (recall that resids always start from 0).

        Raises
        ------
        SSException
            If the residue is not found in the resid_with_CA list an exception
            is raised
        """
        if R1 not in self.resid_with_CA:
            raise SSException(f"Resid {R1} lacks an alpha carbon atom")

        return None

    # ........................................................................
    #
    def __get_subtrajectory(self, traj, stride):
        """Internal function which returns a subtrajectory. Expects `traj` to
        be an `mdtraj` trajectory object and `stride` to be an `int`.

        Parameters
        ----------
        traj: mdtraj.Trajectory
            An instance of an `mdtraj.Trajectory` which is non-empty - i.e.
            contains at least 1 frame.

        stride: int
            The non-zero number of steps to perform while iterating across
            the input trajectory, `traj`.

        Returns
        -----------
        mdtraj.Trajectory
            A sliced trajectory which contains the frames selected every
            `stride` step from the input trajectory, `traj`.
        """

        self.__check_stride(stride)
        stride = int(stride)

        if stride == 1:
            return traj
        else:
            return traj[::stride]

    # ........................................................................
    #
    def __get_resid_with_CA(self):
        """Internal function which should only be needed during initialization.
        Defines the list of residues where CA atoms are present, and the list
        of zero-indexed residue indices which contain CA atoms.

        In the case that the first resid in the self.topology object is 0 then
        these two lists are the same (which for MDTraj 1.9.5 or higher should
        always be the same) but for systems with multiple protein chains in
        MDTraj 1.9.4 or lower the residuesWithCA and idxWithCA willn differe
        for the second chain and onwards.

        This list is then assigned to the property variable ``self.resid_with_CA`` .

        Note this is quite slow for large trajectories

        Returns
        -----------
        list of int
            Ascending list of resids that have exactly one C-alpha atom
            (cap / non-standard residues without a unique CA are excluded).

        See also
        ------------
        resid_with_CA
        """

        # if this is a one-bead-per-residue coarse-grained chain we initialize
        # both the CA and 'all atoms' tables for every residue here. Every
        # residue is then its own CA, so resid_with_CA is simply 0..n-1.
        if self.__cg_onechain:
            self.__initialize_cg_atoms()
            return list(range(self.__num_residues))

        # All-atom path: a single pass over the topology atoms is dramatically
        # faster than one topology.select() per residue (the historical
        # initialization bottleneck). We then reproduce *exactly* the cache
        # side effects the old per-residue get_CA_index()/__residue_atom_lookup()
        # path produced, so downstream behaviour is byte-for-byte identical:
        #   * every residue gets a __residue_atom_table[ridx] dict whose 'CA'
        #     entry is the same array topology.select(...) would have returned
        #     (length-1 for a single CA, empty for caps, length-N otherwise);
        #   * __CA_residue_atom[ridx] is set only for residues with exactly
        #     one CA, to that array's [0] element (a numpy integer scalar,
        #     not a Python int - several callers/tests depend on the dtype);
        #   * resid_with_CA keeps residues with exactly one CA, in ascending
        #     topology order.
        ca_atoms_for_resid = {}
        for atom in self.topology.atoms:
            if atom.name == "CA":
                ca_atoms_for_resid.setdefault(atom.residue.index, []).append(atom.index)

        resid_with_CA = []
        for res in self.topology.residues:
            ridx = res.index
            ca_atoms = ca_atoms_for_resid.get(ridx, [])

            if ridx not in self.__residue_atom_table:
                self.__residue_atom_table[ridx] = {}
            ca_array = _readonly(np.array(ca_atoms, dtype=np.int64))
            self.__residue_atom_table[ridx]["CA"] = ca_array

            if len(ca_array) == 1:
                resid_with_CA.append(ridx)
                self.__CA_residue_atom[ridx] = ca_array[0]

        return resid_with_CA

    def __initialize_cg_atoms(self):
        """Internal function that initializes the CA and 'all atoms' for each residue
        in the topology. This is only called if the chain is a single chain and
        coarse grained (1 bead per residue).

        Returns
        -----------
        None
        """

        for res in self.topology.residues:
            self.__residue_atom_table[res.index] = {}
            self.__residue_atom_table[res.index]["all_atoms"] = _readonly(
                np.array([res.index])
            )
            self.__residue_atom_table[res.index]["CA"] = _readonly(
                np.array([res.index])
            )

    # ........................................................................
    #
    def __residue_atom_lookup(self, resid, atom_name=None):
        """Memoisation function to lookup the atomic index of a specific
        residues atom. Originally I'd assumed the underlying MDTraj
        ``topology.select()`` operation was basically a lookup, BUT it turns
        out it's actually *really* expensive, so this method converts
        atom/residue lookup information into a dynamic O(1) operation, greatly
        improving the performance of a number of different methods in the
        processes.

        As of Nov 2024, this function also explicitly will short circuit for
        coarse grained chains (1 bead per residue) and raise an exception if
        the atom name is not 'CA' (since that's the only atom we can select
        for a coarse grained chain).

        Parameters
        ----------
        resid: int
            The residue index to lookup. If the residue has not been cached, it will be added to the
            lookup table for later reuse.

        atom_name: str or None {None}
            The name of the atom to lookup which will return the corresponding residue ID. Like the previous parameter,
            if that residue does not exist in the lookup table it will be added for later reuse.

        Returns
        -------
        list
            A list containing all the atoms corresponding to a given residue id that match the input residue id (`resid`)
            or, the residue corresponding to the atom name (`atom_name`).

        Raises
        ------
        SSException
            -  If the atom name is not 'CA' and the chain is coarse grained (1 bead per residue).
        """

        # an out-of-range (or non-integer) resid used to be looked up anyway:
        # topology.select() returned an empty array, which was cached under
        # the bogus resid and handed back as "no atoms" rather than raising.
        # The check is cheap, so it runs on every call (a float such as 3.0
        # would otherwise hit the cache entry of residue 3).
        self.__check_single_residue(resid)
        if resid not in self.__residue_atom_table:
            self.__residue_atom_table[resid] = {}

        # if we haven't specified an atom look up ALL the atoms associated with this residue
        if atom_name is None:
            # if all_atoms not yet associated with this residue
            if "all_atoms" not in self.__residue_atom_table[resid]:
                self.__residue_atom_table[resid]["all_atoms"] = _readonly(
                    self.topology.select(f"resid {resid}")
                )

            # return set of all atoms
            return self.__residue_atom_table[resid]["all_atoms"]

        # if atom_ame not yet associated with this resid lookup
        # the atom_name from the underlying topology
        if atom_name not in self.__residue_atom_table[resid]:
            # if our chain is a single chain and coarse grained (1 bead per residue)
            # we actually raise an exception if that atom name is not CA
            if self.__cg_onechain:
                if atom_name != "CA":
                    raise SSException(
                        "Trying to select a single atom for a coarse grained chain, but the atom name is not 'CA'. SOURSOP requires all bead atoms to be defined as 'CA'"
                    )

            self.__residue_atom_table[resid][atom_name] = _readonly(
                self.topology.select(f'resid {resid} and name "{atom_name}"')
            )

        # at this point we know the resid-atom_name pair is in the table
        # so goahead and look it up!
        return self.__residue_atom_table[resid][atom_name]

    # ........................................................................
    #
    def __get_selection_atoms(self, region=None, backbone=True, heavy=False):
        """Function which returns a list of atoms associated with the residues
        defined by the region keyword. If no region is supplied this returns
        the entire region (NME/ACE caps included).

        Parameters
        ----------

        region : `np.array`, `list`, or `tuple` {None}
            An array_like object of size 2 which defines the first and last
            residue (INCLUSIVE) for a region to be examined.

        backbone: bool {True}
            Boolean flag to determine if only the backbone atoms should be
            returned, or if all the full chain's atoms should be included
            (i.e. including sidechain).

        heavy: bool {False}
            Boolean flag to determine if we should only select heavy atoms
            or not (i.e. not H).


        Returns
        -------
        selectionatoms
            A `numpy.array` comprised of atom indices corresponding to the
            residues in a given region.

        Raises
        ------
        SSException
            When ``region`` is not of length two, when either endpoint is not
            a non-negative integer, or when the selection matches no atoms
            (e.g. a region wholly beyond the chain). Reversed endpoints are
            swapped, and an upper endpoint past the last residue is clipped
            to it.
        """

        # resolve and validate the region. Endpoints used to be pasted into an
        # mdtraj selection string unchecked: a negative one crashed the
        # selection parser and one past the chain end was silently clipped.
        if region is None:
            R1, R2 = 0, self.n_residues - 1
        else:
            try:
                n_endpoints = len(region)
            except TypeError:
                n_endpoints = -1
            if n_endpoints != 2:
                raise SSException(
                    f"Trying to select a subsection of atoms, but the provided 'region' tuple/list is not of exactly length two [region={region}].\nCould indicate a problem, so be safe raising an exception"
                )
            R1, R2 = region[0], region[1]
            for value in (R1, R2):
                if not isinstance(value, numbers.Integral) or isinstance(value, bool):
                    raise SSException(
                        f"region endpoints must be integer residue indices; received {region!r}"
                    )
                if value < 0:
                    raise SSException(
                        f"region endpoints must be non-negative residue indices; received {region!r}"
                    )
            R1, R2 = int(R1), int(R2)
            # reversed endpoints are swapped, as for the R1/R2 methods
            if R1 > R2:
                R1, R2 = R2, R1
            # a region lying wholly beyond the chain selects nothing
            if R1 > self.n_residues - 1:
                raise SSException(
                    f"The provided 'region' {list(region)} selects no atoms - both "
                    f"endpoints are inclusive residue indices and this chain has "
                    f"residues 0 to {self.n_residues - 1}."
                )
            # an upper endpoint past the chain end is clipped to the last
            # residue (deliberately preserved since 2.0.4, so e.g.
            # region=[0, n_residues] keeps working)
            R2 = min(R2, self.n_residues - 1)

        key = (R1, R2, bool(backbone), bool(heavy))
        if key in self.__selection_cache:
            return self.__selection_cache[key]

        # Built atom by atom rather than with mdtraj's 'backbone' keyword,
        # which also requires mdtraj to recognise the residue as protein and so
        # silently dropped the backbone of residues such as ASH. A backbone atom
        # is N/CA/C/O of a residue mdtraj calls protein (caps included, as
        # before) or of any CA-bearing residue; waters and ions in a chain
        # (e.g. a single-chain GRO system) still never qualify. 'heavy' drops
        # every atom with atomic number <= 1 (H, D and virtual sites).
        ca_bearing = set(self.__resid_with_CA)
        selection = []
        for atom in self.topology.atoms:
            ridx = atom.residue.index
            if ridx < R1 or ridx > R2:
                continue
            if backbone:
                if atom.name not in ("N", "CA", "C", "O"):
                    continue
                if not (atom.residue.is_protein or ridx in ca_bearing):
                    continue
            if heavy and (atom.element is None or atom.element.atomic_number <= 1):
                continue
            selection.append(atom.index)
        selectionatoms = _readonly(np.array(selection, dtype=np.int64))

        # An empty selection must not propagate: mdtraj's rmsd() on an empty
        # atom set returns uninitialized-memory garbage and then segfaults the
        # interpreter.
        if len(selectionatoms) == 0:
            if region is None:
                raise SSException(
                    "Atom selection matched no atoms - this chain appears to "
                    "contain no backbone atoms."
                )
            raise SSException(
                f"The provided 'region' {list(region)} selects no atoms - both "
                f"endpoints are inclusive residue indices and this chain has "
                f"residues 0 to {self.n_residues - 1}."
            )

        self.__selection_cache[key] = selectionatoms
        return selectionatoms

    # ........................................................................
    #
    def print_residues(self, verbose=True):
        """Map each zero-indexed residue position to its PDB resname-number label.

        Useful when debugging cap/non-cap offsets or aligning SOURSOP residue
        indices against a published PDB numbering.

        Parameters
        ----------
        verbose : bool, optional
            If True (default), also prints each ``"<idx> --> <resname-resid>"``
            line to stdout. If False, the list is returned silently.

        Returns
        -------
        list of [int, str]
            One ``[index, label]`` pair per residue, in topology order, where
            ``index`` is the 0-based SOURSOP residue index and ``label`` is
            ``"RESNAME-NUMBER"`` using the residue number from the input PDB
            (mdtraj's ``resSeq``; see :meth:`get_amino_acid_sequence`).

        Example
        -------
        >>> mapping = protein.print_residues(verbose=False)
        >>> mapping[:3]    # a capped chain whose PDB numbering starts at 1
        [[0, 'ACE-1'], [1, 'MET-2'], [2, 'ALA-3']]
        """

        AA = self.get_amino_acid_sequence()
        return_list = []
        for i in range(0, len(AA)):
            if verbose is True:
                print(f"{i} --> {AA[i]}")
            return_list.append([i, AA[i]])
        return return_list

    # ........................................................................
    #
    def get_residue_atom_indices(self, resid, atom_name=None):
        """Look up the atom indices that belong to a specific residue.

        Results are memoised on first lookup so repeated calls for the same
        ``(resid, atom_name)`` pair are essentially free. The previous name of
        this method was ``residue_atom_com()``.

        Parameters
        ----------
        resid : int
            Resid of the residue to look up.
        atom_name : str, optional
            If given, restrict the result to atoms whose name matches this
            string (e.g. ``"CA"``, ``"CB"``, ``"N"``). If None (default), all
            atoms of the residue are returned.

        Returns
        -------
        list of int
            Atom indices into the underlying mdtraj topology that satisfy the
            ``resid`` / ``atom_name`` filter. An atom name that does not occur
            in the residue gives an empty list.

        Raises
        ------
        SSException
            If ``resid`` is negative or not smaller than ``n_residues``
            (prior to 2.0.6 an out-of-range resid returned an empty list).

        Example
        -------
        >>> ca_atoms = protein.get_residue_atom_indices(5, atom_name='CA')
        >>> all_atoms = protein.get_residue_atom_indices(5)
        """

        return self.__residue_atom_lookup(resid, atom_name)

    # ........................................................................
    #
    def get_residue_COM(self, resid, atom_name=None):
        """Per-frame centre of mass (COM) of a residue or a specific atom of it.

        The COM is computed once and cached, so repeated calls for the same
        ``(resid, atom_name)`` pair are essentially free. All positions are
        returned in Angstroms.

        Parameters
        ----------
        resid : int
            Resid of the residue to extract.
        atom_name : str, optional
            If given, only the named atom contributes to the COM (a single-atom
            COM is just the atom's position). If None (default), every atom of
            the residue contributes.

        Returns
        -------
        np.ndarray
            Array of shape ``(n_frames, 3)`` giving the COM ``(x, y, z)`` of
            the residue in each frame. The array is cached and returned
            read-only; copy it (``.copy()``) before modifying it in place.

        Example
        -------
        >>> com = protein.get_residue_COM(5)              # full-residue COM
        >>> ca  = protein.get_residue_COM(5, 'CA')        # CA atom position
        """

        # check its ok...
        self.__check_single_residue(resid)

        # for whole residues (atom_name not specified)
        if atom_name is None:
            if resid not in self.__residue_COM:
                atoms = self.__residue_atom_lookup(resid)
                TRJ_1 = self.traj.atom_slice(atoms)
                # read-only: this array is cached and handed back by reference
                self.__residue_COM[resid] = _readonly(
                    10 * md.compute_center_of_mass(TRJ_1)
                )
                del TRJ_1

            return self.__residue_COM[resid]

        else:
            # if resid is not yet in table, create an empty dicitionary
            if resid not in self.__residue_atom_COM:
                self.__residue_atom_COM[resid] = {}

            if atom_name not in self.__residue_atom_COM[resid]:
                atoms = self.__residue_atom_lookup(resid, atom_name)
                # an empty selection used to slip through to
                # compute_center_of_mass and come back as (0, 0, 0)
                if len(atoms) == 0:
                    raise SSException(
                        f"Unable to find atom [{atom_name}] in residue {resid}"
                    )
                TRJ_1 = self.traj.atom_slice(atoms)
                self.__residue_atom_COM[resid][atom_name] = _readonly(
                    10 * md.compute_center_of_mass(TRJ_1)
                )
                del TRJ_1

            return self.__residue_atom_COM[resid][atom_name]

    # ........................................................................
    #
    def get_amino_acid_sequence(self, oneletter=False, numbered=True):
        """Return the amino-acid sequence of the protein in several formats.

        Every residue of the chain appears, caps (ACE / NME / NH2 / FOR)
        included. The three-letter form uses the residue names exactly as
        recorded in the topology. The one-letter form covers the 20 standard
        amino acids, their common force-field protonation / tautomer names
        (HIE/HID/HIP, HSD/HSE/HSP, ASH, GLH, LYN, CYX, CYM, which fold onto the
        parent residue) and the caps (``<``, ``>``, ``(``, ``)``); any other
        residue (e.g. SEP, TPO, KAC, AIB) raises an ``SSException`` in
        one-letter mode.

        Parameters
        ----------
        oneletter : bool, optional
            If True, use single-letter amino-acid codes. If False (default),
            use three-letter codes.
        numbered : bool, optional
            If True (default), append the residue number to each entry as a
            ``"RESNAME-NUMBER"`` string. Note the number is the residue's
            number in the input PDB (mdtraj's ``resSeq``), not SOURSOP's
            0-based residue index; for a PDB numbered from 1 the two differ
            by one. If False, just the resname.

        Returns
        -------
        list of str OR str
            * ``oneletter=False, numbered=True`` -> ``['MET-1', 'ALA-2', ...]``
              (PDB residue numbers)
            * ``oneletter=False, numbered=False`` -> ``['MET', 'ALA', ...]``
            * ``oneletter=True, numbered=True`` -> the full one-letter string,
              e.g. ``"MA..."``
            * ``oneletter=True, numbered=False`` -> ``['M', 'A', ...]``

        Example
        -------
        >>> protein.get_amino_acid_sequence(oneletter=True, numbered=True)
        'MAAEELANAK...'
        >>> protein.get_amino_acid_sequence()[:3]    # PDB numbering from 1
        ['MET-1', 'ALA-2', 'ALA-3']
        """

        if oneletter:
            if self.__amino_acids_1LTR is None:
                res = []
                for i in self.topology.residues:
                    # fold force-field protonation/tautomer names (HIE, HID,
                    # HIP, ASH, GLH, CYX, ...) onto the parent residue; these
                    # used to raise a bare KeyError, which took out every
                    # caller that needs the one-letter sequence (including
                    # the PENGUIN excluded-volume path)
                    resname = normalize_residue_name(i.name.upper())
                    try:
                        res.append(THREE_TO_ONE[resname])
                    except KeyError:
                        raise SSException(
                            f"Residue {i.name} (residue index {i.index}) has no "
                            "one-letter code. get_amino_acid_sequence(oneletter=True) "
                            "supports the 20 standard amino acids, their common "
                            "protonation/tautomer variants (HIE/HID/HIP, HSD/HSE/HSP, "
                            "ASH, GLH, LYN, CYX, CYM) and the ACE/NME/NH2/FOR caps. "
                            "Use oneletter=False for the three-letter sequence."
                        ) from None
                self.__amino_acids_1LTR = "".join(res)

        else:
            if self.__amino_acids_3LTR is None:
                res = []
                for i in self.topology.residues:
                    res.append(f"{i.name}-{i.resSeq}")
                self.__amino_acids_3LTR = res

        # if numbered requsted
        if numbered:
            if oneletter:
                return self.__amino_acids_1LTR
            else:
                return list(self.__amino_acids_3LTR)

        # else strip out the numbering with list comprehension
        else:
            if oneletter:
                return [x.split("-")[0] for x in self.__amino_acids_1LTR]
            else:
                return [x.split("-")[0] for x in self.__amino_acids_3LTR]

    # ........................................................................
    #
    def get_CA_index(self, resid):
        """Return the atom index of the alpha-carbon (CA) for a residue.

        Results are memoised on first lookup so repeated calls are essentially
        free. Raises ``SSException`` if the residue does not have exactly one
        CA atom (e.g. cap residues like ACE / NME have none).

        Parameters
        ----------
        resid : int
            Resid whose CA atom should be returned.

        Returns
        -------
        int
            The mdtraj atom index of the CA atom of residue ``resid``.

        Raises
        ------
        SSException
            If the residue has no CA atom (caps, non-standard residues, or
            coarse-grained beads named differently).

        Example
        -------
        >>> protein.get_CA_index(5)
        37
        """

        if resid not in self.__CA_residue_atom:
            return_val = self.__residue_atom_lookup(resid, "CA")

            if len(return_val) == 1:
                self.__CA_residue_atom[resid] = return_val[0]
            else:
                raise SSException(f"get_CA_index - unable to find residue {resid}")

        return self.__CA_residue_atom[resid]

    # ........................................................................
    #
    def get_all_atomic_indices(self, resid):
        """Return every atom index that belongs to a residue.

        Results are memoised on first lookup so repeated calls for the same
        ``resid`` are essentially free.

        Parameters
        ----------
        resid : int
            Resid whose atoms should be returned.

        Returns
        -------
        list of int
            Atom indices (into the underlying mdtraj topology) for every atom
            of residue ``resid``.

        Raises
        ------
        SSException
            If ``resid`` is negative or not smaller than ``n_residues``.

        Example
        -------
        >>> protein.get_all_atomic_indices(5)
        [35, 36, 37, ..., 49]
        """

        return self.__residue_atom_lookup(resid)

    # ........................................................................
    #
    def get_multiple_CA_index(self, resID_list=None):
        """Return CA atom indices for many residues at once.

        Convenience wrapper around :meth:`get_CA_index` that handles three
        input forms: a single integer, a list of integers, or ``None``
        (meaning "every residue with a CA"). Residues without a CA are
        silently skipped rather than raising.

        Parameters
        ----------
        resID_list : int, list of int, or None, optional
            * ``None`` (default) -> use :attr:`resid_with_CA` (every residue
              that has a CA).
            * A single integer (``int`` or any ``np.integer``) -> wrap in a
              list, return one-element list.
            * A ``list[int]`` -> look up each in turn, skipping residues
              that have no CA (caps). An index outside the chain raises
              ``SSException``.

        Returns
        -------
        list of int
            CA atom indices, in the same order as the input residues.

        Example
        -------
        >>> protein.get_multiple_CA_index([5, 10, 15])
        [37, 86, 134]
        >>> all_ca = protein.get_multiple_CA_index()   # every CA
        """

        # a 0-d numpy array is a single index too
        if isinstance(resID_list, np.ndarray) and resID_list.ndim == 0:
            resID_list = resID_list.item()

        # if we've just passed a single unlisted integer (python int or any
        # numpy integer type) then just return the single residue associated
        # with it
        if isinstance(resID_list, numbers.Integral) and not isinstance(
            resID_list, bool
        ):
            return [self.get_CA_index(int(resID_list))]

        # if no value passed grab all the residues
        if resID_list is None:
            resID_list = self.resid_with_CA

        CAlist = []
        for res in resID_list:
            # an index outside the chain is an error; a real residue without
            # a CA (a cap) is skipped quietly, as documented. Both used to be
            # skipped, with the error printed to stdout.
            self.__check_single_residue(res)
            if res not in self.__resid_with_CA:
                continue
            CAlist.append(self.get_CA_index(res))

        return CAlist

    # ........................................................................
    #
    def calculate_all_CA_distances(
        self, residueIndex, mode="CA", only_C_terminal_residues=True, stride=1
    ):
        """Distances between a reference residue and every other CA residue.

        Computes either CA-CA or COM-COM distances from ``residueIndex`` to
        all other residues in the chain that have a CA atom. By default only
        residues C-terminal of the reference are considered, which is the
        right choice when building an all-vs-all upper-triangular matrix.

        Distance is returned in Angstroms.

        Parameters
        ----------
        residueIndex : int
            Reference residue. If it is a residue of the chain without a CA
            atom (a cap), the function returns ``-1`` rather than raising; an
            index outside the chain raises ``SSException``.
        mode : {'CA', 'COM'}, optional
            * ``'CA'`` (default) - distance between alpha-carbon atoms.
            * ``'COM'`` - distance between residue centres of mass.
        only_C_terminal_residues : bool, optional
            If True (default) only consider residues with index strictly
            greater than ``residueIndex``. If False, also include residues
            N-terminal of the reference.
        stride : int, optional
            Use every ``stride``-th frame. Default is 1.

        Returns
        -------
        np.ndarray or int
            * On success: array of shape ``(n_frames_after_stride, M)`` where
              ``M`` is the number of CA-bearing residues considered - those
              after ``residueIndex`` by default, or every CA-bearing residue
              (the reference residue included, as a zero column) when
              ``only_C_terminal_residues=False``.
            * If ``residueIndex`` has no CA: the integer ``-1``.

        Raises
        ------
        SSException
            If ``mode`` is not one of ``'CA'`` or ``'COM'``.

        Example
        -------
        >>> d = protein.calculate_all_CA_distances(5)
        >>> d.shape
        (1000, 86)
        """

        # validate input
        ssutils.validate_keyword_option(mode, ["CA", "COM"], "mode")
        self.__check_stride(stride)

        # an out-of-range (or non-integer) residue is an error; only a real
        # residue without a CA (a cap) gives the documented -1. Out-of-range
        # indices used to return -1 too.
        self.__check_single_residue(residueIndex)
        if residueIndex not in self.__resid_with_CA:
            return -1
        CA_base = self.get_CA_index(residueIndex)

        # number of frames after striding, for the empty (no partner) case
        n_strided = len(range(0, self.n_frames, int(stride)))

        # list of atomic indices for C-alpha atoms we care about
        CAlist = []

        ##
        ## Block to use if using CA as base for computing distances
        ##
        if mode == "CA":
            for residue in self.resid_with_CA:
                # only compute distances bigger than the residueIndex
                # such that by default full iteration calculates the
                # non-redundant map (i.e. the half diagonal)
                if residue <= residueIndex and only_C_terminal_residues:
                    continue

                # build a list of c-alpah atomic indices
                CAlist.append(self.get_CA_index(residue))

            # now we construct a nested list of lists of pairs to compute distances
            # between
            pairs = []
            for CA in CAlist:
                pairs.append([CA_base, CA])

            if len(pairs) == 0:
                # no partner residues: an empty (n_frames, 0) block, the same
                # shape convention as the non-empty case
                return np.zeros((n_strided, 0))

            local_traj = self.__get_subtrajectory(self.traj, stride)

            # 10* for angstroms
            return 10 * md.compute_distances(
                local_traj, np.array(pairs), periodic=False
            )

        if mode == "COM":
            ##
            ## Block to use if using COM as base for computing distances
            ##
            return_distances = []

            # cycle over each resid for a residue with a CA atom
            for residue in self.resid_with_CA:
                # only compute distances bigger than the residueIndex
                # such that by default full iteration calculates the
                # non-redundant map (i.e. the half diagonal)
                if residue <= residueIndex and only_C_terminal_residues:
                    continue

                return_distances.append(
                    self.get_inter_residue_COM_distance(
                        residueIndex, residue, stride=stride
                    )
                )

            if len(return_distances) == 0:
                return np.zeros((n_strided, 0))

            # finally convert list to numpy array and flip so returns in same format as CA mode
            return np.array(return_distances).transpose()

    # ........................................................................
    #
    def get_distance_map(
        self,
        mode="CA",
        RMS=False,
        stride=1,
        return_instantaneous_maps=False,
        weights=False,
        verbose=True,
        etol=0.0000001,
    ):
        """Inter-residue distance map (and its standard deviation).

        Builds the full N x N matrix of inter-residue distances where N is
        the number of residues with a CA atom (ACE / NME caps are therefore
        excluded). Distances are returned in Angstroms. The matrix is upper
        triangular (entries below the diagonal are zero).

        Parameters
        ----------
        mode : {'CA', 'COM'}, optional
            * ``'CA'`` (default) - distances between alpha-carbon atoms.
            * ``'COM'`` - distances between residue centres of mass.
        RMS : bool, optional
            If True, report root-mean-square distances
            :math:`\\sqrt{\\langle r_{ij}^2 \\rangle}`, the polymer-physics
            order parameter. If False (default), report the ensemble mean
            :math:`\\langle r_{ij} \\rangle`.
        stride : int, optional
            Use every ``stride``-th frame. Default is 1 (every frame).
        return_instantaneous_maps : bool, optional
            If True, the first element of the returned tuple is a 3D array
            ``(n_frames, N, N)`` of per-frame distance maps rather than the
            2D ensemble-average map. Per-frame maps are always plain
            distances in Angstroms regardless of ``RMS`` (which only affects
            how the ensemble average is taken). Default is False.
        weights : list or np.ndarray, optional
            Per-frame weights for re-weighted averaging (e.g. T-WHAM output).
            Default ``False`` means uniform weighting. With weights the
            std-map is the weighted population standard deviation of each
            distance, matching
            :meth:`SSTrajectory.get_interchain_distance_map <soursop.sstrajectory.SSTrajectory.get_interchain_distance_map>`
            (prior to 2.0.6 it was returned as ``None``).
        verbose : bool, optional
            If True (default), print one status line per row of the matrix.
            This calculation can be slow on long trajectories.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        tuple of (np.ndarray, np.ndarray)
            ``(distance_map, std_distance_map)`` where:

            * ``distance_map`` is ``(N, N)`` ensemble-mean distances (or
              ``(n_frames, N, N)`` per-frame distances if
              ``return_instantaneous_maps=True``).
            * ``std_distance_map`` is ``(N, N)`` per-pair standard
              deviations of the distance across frames, in Angstroms
              whether or not ``RMS`` is set (prior to 2.0.6 the ``RMS=True``
              std map was the standard deviation of the *squared* distance,
              in Angstroms^2). With ``weights`` this is the weighted
              population standard deviation (prior to 2.0.6 it was ``None``).

        Example
        -------
        >>> mean_map, std_map = protein.get_distance_map(verbose=False)
        >>> mean_map.shape
        (92, 92)
        >>> rms_map, _ = protein.get_distance_map(mode='COM', RMS=True, verbose=False)
        """

        ssutils.validate_keyword_option(mode, ["CA", "COM"], "mode")

        weights = self.__check_weights(weights, stride, etol)

        # use the previously identified residues with CA
        residuesWithCA = self.resid_with_CA

        # initialize empty matrices that we're gonna fill up
        n_res = len(self.resid_with_CA)

        # if we want to return ALL the distance maps...
        if return_instantaneous_maps is True:
            # use this to empircally work out dimensions of return dime
            test_data = self.calculate_all_CA_distances(
                self.resid_with_CA[0], mode=mode, stride=stride
            )
            distance_map = np.zeros([n_res, test_data.shape[0], n_res])

        # if we want to return JUST the average...
        else:
            distance_map = np.zeros([n_res, n_res])

        # return same standard deviation either way...
        std_distance_map = np.zeros([n_res, n_res])

        # cycle over CA-containing residues - note we have to define this SM_index
        # because the matrix itself indices from 0 onwards (not from the first
        # residue index)
        SM_index = 0
        for resIndex in self.resid_with_CA[0:-1]:
            ssio.status_message(
                f"On protein residue {SM_index} (overall residue index = {resIndex}) of {int(len(residuesWithCA))} [distance calculations]",
                verbose,
            )

            # get all CA-CA distances between the residue of index resIndex and every other residue.
            # Note this gives the non-redudant upper triangle.
            full_data = self.calculate_all_CA_distances(
                resIndex, mode=mode, stride=stride
            )

            # if we want root mean square then square each distance for the
            # averaging step only. full_data itself is left as plain distances
            # so the instantaneous maps (if requested) are always in Angstroms
            # (prior to 2.0.6 they came back as squared distances when RMS=True)
            if RMS:
                avg_input = np.power(full_data, 2)
            else:
                avg_input = full_data

            # calculate mean and standard deviation
            if weights is not False:
                mean_data = np.average(avg_input, 0, weights=weights)

                # if we want RMS then NOW take square root of <rij^2>
                if RMS:
                    mean_data = np.sqrt(mean_data)

                # weighted (population) standard deviation of the distance
                # itself, in Angstroms - the same estimator used by
                # SSTrajectory.get_interchain_distance_map. Prior to 2.0.6 the
                # std map was returned as None whenever weights were given
                std_data = ssutils.weighted_std(full_data, weights, axis=0)
            else:
                mean_data = np.mean(avg_input, 0)

                # if we want RMS then NOW take square root of <rij^2>
                if RMS:
                    mean_data = np.sqrt(mean_data)

                # the std map is always the spread of the distance itself (in
                # Angstroms). Prior to 2.0.6 it was taken on avg_input, so with
                # RMS=True it was the std of r^2 in Angstroms^2 - a different
                # quantity in different units from the map it accompanied
                std_data = np.std(full_data, 0)

            # update the maps appropriately and increment the counter
            if return_instantaneous_maps is True:
                distance_map[SM_index].transpose()[1 + SM_index :] = (
                    full_data.transpose()
                )

            else:
                distance_map[SM_index][1 + SM_index : len(residuesWithCA)] = mean_data

            # update the std map (unweighted or weighted)
            std_distance_map[SM_index][1 + SM_index : len(residuesWithCA)] = std_data

            SM_index = SM_index + 1

        if return_instantaneous_maps is True:
            # note we have to transpose the distance map so the 1st index is the
            # frame index
            return (np.transpose(distance_map, axes=[1, 0, 2]), std_distance_map)
        else:
            return (distance_map, std_distance_map)

    # ........................................................................
    #
    def get_polymer_scaled_distance_map(
        self,
        nu=None,
        A0=None,
        min_separation=10,
        mode="fractional-change",
        stride=1,
        weights=False,
        etol=0.0000001,
        verbose=True,
    ):
        """Quantify how each inter-residue distance deviates from a homopolymer model.

        For a homopolymer the root-mean-square inter-residue distance scales
        as :math:`\\sqrt{\\langle r_{ij}^2 \\rangle} = A_0 |i-j|^{\\nu}`. This
        method builds an N x N matrix (over the CA-bearing residues) where
        each entry quantifies how far the observed RMS distance between the
        two residues' centres of mass (the ``mode='COM', RMS=True`` map of
        :meth:`get_distance_map`) is from that homopolymer prediction. The
        deviation can be expressed in several ways (see ``mode``). Because
        the comparison is to RMS COM distances, ``nu`` / ``A0`` supplied by
        hand should come from an RMS fit such as :meth:`get_scaling_exponent`
        (the default when they are omitted), not from mean distances.

        Note that :math:`A_0` here is the prefactor of the inter-residue
        distance scaling and is NOT the same numerical value as the
        :math:`R_0` prefactor that defines :math:`R_g = R_0 N^{\\nu}`. The
        scaling exponent :math:`\\nu` should typically lie in
        ``[0.33, 0.598]`` for real polymers.

        If ``nu`` and ``A0`` are not supplied, the homopolymer model is fit
        automatically by :meth:`get_scaling_exponent` (with default settings)
        and that fit is used as the reference model.

        Parameters
        ----------
        nu : float, optional
            Scaling exponent used as the homopolymer reference. If supplied,
            ``A0`` must also be supplied. If ``None`` (default), both are
            obtained by calling :meth:`get_scaling_exponent`.
        A0 : float, optional
            Scaling prefactor for the homopolymer reference; paired with
            ``nu``.
        min_separation : int, optional
            Minimum sequence separation ``|i-j|`` for which a deviation is
            computed. Entries with separations below this threshold are filled
            with the mode-dependent default value (0 for the change modes,
            1 for ``'scaled'``). Default is 10.
        mode : {'fractional-change', 'signed-fractional-change', 'signed-absolute-change', 'scaled'}, optional
            How to quantify the deviation between the observed RMS COM distance
            :math:`r_{ij}` and the homopolymer prediction :math:`p_{ij}`:

            * ``'fractional-change'`` (default): :math:`|r_{ij} - p_{ij}| / p_{ij}`.
              Unsigned magnitude.
            * ``'signed-fractional-change'``: :math:`(r_{ij} - p_{ij}) / p_{ij}`.
              Positive => expansion vs. the homopolymer, negative => contraction.
            * ``'signed-absolute-change'``: :math:`r_{ij} - p_{ij}` (Angstroms).
            * ``'scaled'``: :math:`r_{ij} / p_{ij}` (default value 1 on near-diagonal).
        stride : int, optional
            Use every ``stride``-th frame for the distance map. Default is 1.
        weights : list or np.ndarray, optional
            Per-frame weights for re-weighted analysis (e.g. T-WHAM output).
            Default ``False`` means uniform weighting.
        etol : float, optional
            Tolerance for the weights-sum-to-one check. Default ``1e-7``.
        verbose : bool, optional
            If True (default), print status updates during the distance map
            and (when needed) the scaling-exponent fit.

        Returns
        -------
        tuple of (np.ndarray, float, float, float)
            ``(map, nu, A0, redchi)`` where:

            * ``map`` is an ``(N, N)`` numpy matrix of deviations (units
              depend on ``mode``).
            * ``nu`` is the homopolymer scaling exponent used.
            * ``A0`` is the homopolymer scaling prefactor used.
            * ``redchi`` is the reduced chi-squared of the homopolymer fit
              (``-1`` if ``nu`` / ``A0`` were supplied rather than fit).

        Raises
        ------
        SSException
            If ``mode`` is not one of the four allowed values, if
            ``min_separation < 1``, if exactly one of ``nu``/``A0`` is given,
            or if the supplied ``nu``/``A0`` are out of physical range.

        Example
        -------
        >>> m, nu, A0, chi2 = protein.get_polymer_scaled_distance_map(verbose=False)
        >>> m.shape, round(nu, 2)
        ((92, 92), 0.6)
        """

        # First validate keyword
        ssutils.validate_keyword_option(
            mode,
            [
                "fractional-change",
                "scaled",
                "signed-fractional-change",
                "signed-absolute-change",
            ],
            "mode",
        )

        # next check that the minimum separation requested makes sense... (this is only a partial check)
        if min_separation < 1:
            raise SSException("Minimum separation to be used must be greater than 0")

        ## next see if nu or A0 have been provided...

        # If NEITHER provided then do fitting here and now!
        if nu is None and A0 is None:
            ssio.status_message("Fitting data to homopolymer mode...", verbose)

            # remind that this is the old get_scaling_exponent_v2()
            # ALSO note this uses COM which is also how the distance map is computed
            SE = self.get_scaling_exponent(
                verbose=False, weights=weights, stride=stride, etol=etol
            )
            nu = SE[0]
            A0 = SE[1]
            REDCHI = SE[7]

        elif nu is None:
            raise SSException(
                f"A0 parameter provided [{A0:.5f}] but nu was not. Must provide BOTH or neither (in which case fitting is done)"
            )

        elif A0 is None:
            raise SSException(
                f"nu parameter provided [{nu:.5f}] but A0 was not. Must provide BOTH or neither (in which case fitting is done)"
            )

        # else both were provided so we double check they're valid..
        else:
            # sanity check nu
            if nu <= 0 or nu > 1:
                raise SSException(
                    "Nu parameter must be in interval 0 < nu <= 1 (and probably should be between 0.33 and 1.0...)"
                )

            # sanity check A0
            if A0 <= 0:
                raise SSException("A0 paameter must be greater than 0")

            # not computing a reduced chi
            REDCHI = -1

        # We now define a function which will evaluate how we assess the deviation (or lack thereof) from the
        # traditional polymer scaling behaviour. This just saves us having if/then statements that get evaluated
        # on each loop of the analysis script below, and also makes it easy to add in additional 'modes'

        if mode == "fractional-change":

            def d_funct(dMap_val, p_val):
                return abs(dMap_val - p_val) / p_val

            default_val = 0

        elif mode == "signed-fractional-change":

            def d_funct(dMap_val, p_val):
                return (dMap_val - p_val) / p_val

            default_val = 0

        elif mode == "signed-absolute-change":

            def d_funct(dMap_val, p_val):
                return dMap_val - p_val

            default_val = 0

        elif mode == "scaled":

            def d_funct(dMap_val, p_val):
                return dMap_val / p_val

            default_val = 1

        ## Now we've set everything up we can actually compute some numbers

        # first compute and get the distance map (note [0] means we get first element
        # which is mean distance ([1] is STDEV)
        distance_map = self.get_distance_map(
            mode="COM",
            RMS=True,
            stride=stride,
            weights=weights,
            verbose=False,
            etol=etol,
        )[0]

        # get distance map dimensions (will be a square so just take X-dim)
        dimensions = distance_map.shape[0]

        if dimensions <= min_separation:
            raise SSException(
                f"min_separation ({min_separation}) must be smaller than the number of "
                f"CA-bearing residues ({dimensions}); this chain is too short for it"
            )

        # compute expected distance given the standard polymer scaling model
        expected_distances = sstools.powermodel(list(range(0, dimensions)), nu, A0)

        # initialize the return matrix and then populate for distances that are
        # above the minimum threshold. We only populate upper right triangle
        return_matrix = np.zeros((dimensions, dimensions))
        for i in range(0, dimensions):
            for j in range(0, dimensions):
                if j - i < min_separation:
                    return_matrix[i, j] = default_val
                else:
                    return_matrix[i, j] = d_funct(
                        distance_map[i, j], expected_distances[(j - i)]
                    )

        return (return_matrix, nu, A0, REDCHI)

    # ........................................................................
    #
    def get_local_heterogeneity(
        self,
        fragment_size=10,
        bins=None,
        stride=20,
        verbose=True,
        weights=False,
        etol=0.0000001,
    ):
        """Sliding-window heterogeneity: per-position distribution of intra-window RMSDs.

        At each starting residue ``i`` (from 0 to ``n_residues - fragment_size``)
        the method computes the RMSD of the local ``fragment_size``-residue
        fragment ``[i, i+fragment_size-1]`` (inclusive), pooling every strided
        reference frame against every frame of the trajectory (the reference
        frames are strided; the comparison frames are not, and each reference's
        zero self-comparison is included in the pool), then summarises that
        distribution by its mean, standard deviation, and histogram. Note
        that this is an RMSD-based measure; the Phi parameter of Lyle, Das &
        Pappu (2013) is instead built from the distance-vector dissimilarity
        of :meth:`get_D_vector` (Lyle et al. deliberately avoid RMSD).

        Computational cost scales with ``n_residues * (n_frames / stride)``;
        the default ``stride=20`` keeps things tractable on long trajectories.

        .. note::
            ``weights`` / ``etol`` are accepted for API uniformity with the
            other ensemble-average methods, but supplying ``weights`` raises
            an ``SSException``: this is a pairwise frame-vs-frame measure for
            which a single per-frame probability vector is not well-defined.

        Parameters
        ----------
        fragment_size : int, optional
            Size of the sliding window (residues). Must be ``>= 2`` and
            ``<= n_residues``. Default is 10.
        bins : np.ndarray or list, optional
            Histogram bin edges in Angstroms (at least two). If None
            (default), ``np.arange(0, 100, 0.1)`` is used, i.e. 0.1 Angstrom
            bins spanning 0-100 Angstroms; RMSD values outside the range are
            dropped from the histogram (but not from the mean/std). Prior to
            2.0.6 the default was ``np.arange(0, 10, 0.01)``, a hangover
            from nanometre output, which silently dropped every intra-window
            RMSD of 10 Angstroms or more.
        stride : int, optional
            Use every ``stride``-th frame as a *reference* frame; each
            reference is compared against every frame of the trajectory (the
            comparison frames are not strided). Default 20.
        verbose : bool, optional
            If True (default), print one status line per starting residue.
        weights : False or None, optional
            Accepted only for consistency with the other analysis methods.
            Anything other than ``False`` (default) or ``None`` raises an
            ``SSException`` (see the note above).
        etol : float, optional
            Accepted for consistency with the other analysis methods; not
            used.

        Returns
        -------
        tuple of (list, list, list, np.ndarray)
            ``(mean, std, histo, bins)`` where:

            * ``mean`` (list of float, length
              ``n_residues - fragment_size + 1``):
              mean intra-window RMSD per starting residue.
            * ``std`` (list of float, same length): standard deviation of the
              same RMSD distribution.
            * ``histo`` (list of np.ndarray, same length): histogram counts
              per starting residue.
            * ``bins`` (np.ndarray): the bin edges used (echoed back).

        Raises
        ------
        SSException
            If ``fragment_size`` is out of range, if ``bins`` is not a valid
            1D vector of at least two edges, or if ``weights`` is supplied.

        Example
        -------
        >>> mean, std, hist, bins = protein.get_local_heterogeneity(fragment_size=8)

        References
        ----------
        Lyle N, Das RK, Pappu RV. A quantitative measure for protein
        conformational heterogeneity. J Chem Phys. 2013;139(12):121907.
        """

        # validate bins (Angstroms - the RMSD is returned in Angstroms)
        if bins is None:
            bins = np.arange(0, 100, 0.1)
        else:
            try:
                if len(bins) < 2:
                    raise SSException(
                        "Bins should be a numpy defined vector of values - e.g. np.arange(0,100,0.1)"
                    )
            except TypeError:
                raise SSException(
                    "Bins should be a list, vector, or numpy array of bin edges"
                )

            try:
                bins = np.array(bins, dtype=float)
            except ValueError:
                raise SSException(
                    "Passed bins could not be converted to a numpy array of floats"
                )

        # check stride is ok
        self.__check_stride(stride)

        # get the residue IDXs were going to use
        # res_idx_list = self.residue_index_list
        n_frames = self.n_frames

        # check the fragment_size is appropriate; a float fragment_size used to
        # reach range() and raise a bare TypeError
        if isinstance(fragment_size, bool) or not isinstance(
            fragment_size, numbers.Integral
        ):
            raise SSException(
                f"fragment_size must be an integer; received {fragment_size!r}"
            )
        if fragment_size > self.n_residues:
            raise SSException("fragment_size is larger than the number of residues")
        if fragment_size < 2:
            raise SSException("fragment_size must be 2 or larger")

        # This is a pairwise frame-vs-frame measure (each value is an RMSD
        # between a reference frame and a comparison frame), so a single
        # per-frame probability vector does not map onto the pooled
        # distribution unambiguously. Rather than invent a questionable
        # deterministic weighting we reject it explicitly (the same stance
        # taken for get_internal_scaling(mean_vals=False)). The unweighted
        # path is unchanged. None is the same "no weights" sentinel as False
        # everywhere else in SOURSOP.
        if weights is not False and weights is not None:
            raise SSException(
                "get_local_heterogeneity(): deterministic frame re-weighting "
                "is not well-defined for this pairwise frame-vs-frame RMSD "
                "distribution (each value depends on two frames, not one). "
                "Call without weights."
            )

        meanData = []
        stdData = []
        histo = []

        # cycle over each sub-region in the sequence

        # There are n - k + 1 inclusive windows of k residues.  The region
        # accepted by get_RMSD is inclusive at both ends, hence the final
        # residue is start + fragment_size - 1 (not start + fragment_size).
        for frag_idx in range(0, self.n_residues - fragment_size + 1):
            tmp = []
            ssio.status_message(f"On range {frag_idx}", verbose)

            # for each frame in ensemble, calculate RMSD for that sub-region compared to
            # all other sub-regions (i.e. we're doing a 1-vs-all RMSD calculation for EACH
            # frame (after adjusting for stride) for a subregion of the protein
            for j in range(0, n_frames, stride):
                tmp.extend(
                    self.get_RMSD(
                        j,
                        -1,
                        region=[frag_idx, frag_idx + fragment_size - 1],
                    )
                )

            # compute a histogram for this large dataset
            (b, c) = np.histogram(tmp, bins)
            histo.append(b)

            meanData.append(np.mean(tmp))
            stdData.append(np.std(tmp))

        return (meanData, stdData, histo, bins)

    # ........................................................................
    #
    def get_D_vector(self, stride=20, verbose=True):
        """Pairwise frame-vs-frame conformational dissimilarity vector :math:`D`.

        For every pair of (strided) frames :math:`(A, B)` the method
        computes a single dissimilarity scalar
        :math:`D_{AB} = 1 - V_A \\cdot V_B / (||V_A|| ||V_B||)`
        where :math:`V` is the flattened upper-triangular CA-CA distance
        vector for that frame. This is the input to the Phi parameter of
        Lyle, Das, Pappu (2013).

        Using CA-CA distances (rather than full inter-atomic distances)
        makes the measure backbone-specific and *much* faster than the
        original formulation.

        Parameters
        ----------
        stride : int, optional
            Use every ``stride``-th frame. Default is 20.
        verbose : bool, optional
            If True (default), print one status line per outer-loop frame.

        Returns
        -------
        np.ndarray
            1D array of length :math:`\\binom{n_{frames}/\\text{stride}}{2}`
            containing the pairwise dissimilarity values.

        Raises
        ------
        SSException
            If fewer than two frames remain after striding (note the default
            ``stride=20`` needs at least 21 frames), or the chain has fewer
            than two CA-bearing residues.

        Example
        -------
        >>> D = protein.get_D_vector(stride=20)
        >>> D.mean()   # mean pairwise dissimilarity
        0.27

        References
        ----------
        Lyle N, Das RK, Pappu RV. A quantitative measure for protein
        conformational heterogeneity. J Chem Phys. 2013;139(12):121907.
        """

        # get the list of residues which have CA (typically this means we exlcude
        # ACE and NME)
        residuesWithCA = self.resid_with_CA

        # a pairwise frame comparison needs two frames and a distance vector
        # needs two residues; with the default stride=20 a trajectory of 20
        # frames or fewer used to return an empty array silently, and a chain
        # with a single CA crashed with an IndexError
        self.__check_stride(stride)
        n_strided = len(range(0, self.n_frames, int(stride)))
        if n_strided < 2:
            raise SSException(
                f"get_D_vector(): stride={stride} leaves {n_strided} of "
                f"{self.n_frames} frames, but at least two are needed. Reduce "
                "stride (the default is 20)."
            )
        if len(residuesWithCA) < 2:
            raise SSException("get_D_vector() needs at least two CA-bearing residues")

        # compute number of frames exactly (this is empirical, but ensures we're always consistent with the projected
        # dimensions in the first for-loop)
        tmp = self.calculate_all_CA_distances(
            residuesWithCA[0], stride=stride, only_C_terminal_residues=True
        )
        n_frames = np.shape(tmp)[0]

        all_distances = np.zeros([len(residuesWithCA), len(residuesWithCA), n_frames])

        # first compute upper triangle only (lower traingle is identical and doesn't change the answer
        # so we stick with the upper traingle only)
        SM_index = 0
        for resIndex in residuesWithCA[0:-1]:
            ssio.status_message(
                f"Calculating non redundant distance for res. {resIndex} ", verbose
            )

            vals = self.calculate_all_CA_distances(
                resIndex, stride=stride, only_C_terminal_residues=True
            )

            # have to include a -1 here because we don't have a self:self distance
            all_distances[SM_index][0 : (len(residuesWithCA) - 1) - SM_index] = (
                vals.transpose()
            )
            SM_index = SM_index + 1

        # number of residues we're calculating distances between
        n_res = np.shape(all_distances)[0]

        # reshape to n_frame x n_rij 2D array
        all_distance_tmp = all_distances.transpose().reshape(n_frames, n_res * n_res)

        # find the idx of non-zero elements in the first frame (will be true for all frames - zeros
        # originate because we only computed the upper triangle, so 1/2 of elements in each row of
        # all_distance_tmp are zero
        non_zero_idx = np.nonzero(all_distance_tmp[0])[0]

        # finally extract out the positions that are nonzero, setting us up for the phi analysis
        non_zero_distance = all_distance_tmp[:, non_zero_idx]

        # calculate the D-vector of all frames
        D_vector = []
        for A in range(0, n_frames):
            ssio.status_message(
                f"Running PHI calculation on frame {A} of {n_frames}", verbose
            )

            for B in range(A + 1, n_frames):
                """# This is the old less efficient implementation of the
                algorithm, kept in case,

                # for some reason, the new implementation has issues...

                # get the vector of distances for frame A and frame B - this extracts all the
                # inter-residue distances for frame A and frame B
                VA = all_distances.transpose()[A].flatten()
                VB = all_distances.transpose()[B].flatten()

                # remove zero entries (all real distances MUST be greater
                # than zero because there's a hardsphere potential stopping things actually
                # reaching zero distance (distance is center-of-mass calculated for Ca)

                # we need to calculate the allowed set
                NZ_A = np.nonzero(VA)[0]
                NZ_B = np.nonzero(VB)[0]

                # this finds the positions that in both vectors were non-zero
                all_zero = np.intersect1d(NZ_A, NZ_B)

                # now for those positions extract a new length-match vector for frame
                # A and B that contains only non-zero positions
                VA = VA[all_zero]
                VB = VB[all_zero]
                """

                VA = non_zero_distance[A]
                VB = non_zero_distance[B]

                # and compute the D value for comparing these two frames
                D_vector.append(
                    1 - np.dot(VA, VB) / (np.linalg.norm(VA) * np.linalg.norm(VB))
                )

        return np.array(D_vector)

    # ........................................................................
    #
    def get_RMSD(self, frame1, frame2=-1, region=None, backbone=True, stride=1):
        """Aligned root-mean-square deviation (RMSD) of one frame vs. another (or all).

        Both modes superpose the target onto the reference before computing
        the RMSD, so the result is rotation/translation invariant. Units are
        Angstroms.

        Parameters
        ----------
        frame1 : int
            Index of the reference frame.
        frame2 : int, optional
            Index of the comparison frame. ``-1`` (default) means "every
            frame" — i.e. compute an RMSD trace of ``frame1`` against the
            entire trajectory (subsampled by ``stride``).
        region : list or tuple of length 2, optional
            ``[first_resid, last_resid]`` (inclusive) restricting the atoms
            used to compute and align the RMSD. ``None`` (default) uses the
            full chain. Reversed endpoints are swapped and an upper endpoint
            past the last residue is clipped; negative or non-integer
            endpoints raise.
        backbone : bool, optional
            If True (default), use only the backbone heavy atoms (N, CA, C, O).
            If False, use every atom in the selection.
        stride : int, optional
            Used only when ``frame2 == -1``. Compare ``frame1`` against every
            ``stride``-th frame of the trajectory. Default is 1.

        Returns
        -------
        np.ndarray
            * 1-element array if ``frame2`` is a specific frame index.
            * Length-``ceil(n_frames/stride)`` array if ``frame2 == -1``.

            Values are in Angstroms.

        Example
        -------
        >>> rmsd_traj = protein.get_RMSD(frame1=0)              # frame 0 vs all
        >>> rmsd_pair = protein.get_RMSD(frame1=0, frame2=42)   # frame 0 vs 42
        """

        # get the selection atoms (perform correction if required)
        selectionatoms = self.__get_selection_atoms(region=region, backbone=backbone)

        # set the reference trajectory we're working with
        ref = self.traj

        # if a second frame number was provided with which we're going to work with.
        # Accept NumPy integer types (e.g. from np.arange / np.where) as well as
        # Python int; isinstance(..., int) alone silently rejected np.int64 and
        # fell through to the compare-vs-all-frames branch. A non-integer
        # frame2 (e.g. 3.5) would silently take that same branch, so reject it
        # outright rather than quietly answering a different question.
        if not isinstance(frame2, (int, np.integer)):
            raise SSException(
                f"frame2 must be an integer frame index (or -1 to compare "
                f"against all frames); received {frame2!r}"
            )

        # out-of-range frames used to surface as mdtraj ValueErrors /
        # IndexErrors, and a negative frame1 silently counted from the end
        if not isinstance(frame1, (int, np.integer)) or not (
            0 <= frame1 < self.n_frames
        ):
            raise SSException(
                f"frame1 must be a frame index in [0, {self.n_frames - 1}]; "
                f"received {frame1!r}"
            )
        if frame2 != -1 and not (0 <= frame2 < self.n_frames):
            raise SSException(
                f"frame2 must be -1 or a frame index in [0, {self.n_frames - 1}]; "
                f"received {frame2!r}"
            )

        if frame2 > -1 and isinstance(frame2, (int, np.integer)):
            # our target is now a single (i.e. doing RMSD of two structures)
            target = self.traj.slice(frame2)
        else:
            # else we're going to carry out an RMSD comparison between *every* stride-th
            # frame and frame 1
            target = self.__get_subtrajectory(self.traj, stride)

        # return the RMSD comparison in Angstroms
        return 10 * md.rmsd(target, ref, frame1, atom_indices=selectionatoms)

    # ........................................................................
    #
    def get_Q(
        self,
        protein_average=True,
        region=None,
        beta_const=50.0,
        lambda_const=1.8,
        native_contact_threshold=4.5,
        stride=1,
        native_state_reference_frame=0,
        weights=False,
        etol=0.0000001,
    ):
        """Fraction-of-native-contacts order parameter :math:`Q` (Best et al.).

        Native contacts are defined from a single reference frame (frame
        ``native_state_reference_frame``, by default frame 0) as heavy-atom
        pairs separated by at least 4 residues in sequence and less than
        ``native_contact_threshold`` Angstroms in space. Each frame's
        :math:`Q` is then a sigmoid-weighted fraction of those contacts that
        remain "native-like" in that frame, per the Best, Hummer, Eaton
        formula (Best et al. 2013).

        Q depends only on pairwise atomic distances, so no structural
        alignment is performed and the trajectory coordinates are left
        untouched by this method.

        Parameters
        ----------
        protein_average : bool, optional
            * If True (default), return one Q value per frame (the protein
              average).
            * If False, return per-native-contact and per-residue breakdowns
              in a 5-tuple — useful for visualising which contacts are most
              persistent.
        region : list or tuple of length 2, optional
            ``[first_resid, last_resid]`` (inclusive) restricting the
            residues used to identify native contacts. ``None`` (default)
            uses the full protein. Endpoints are handled as in
            :meth:`get_RMSD`.
        beta_const : float, optional
            Steepness of the sigmoid weighting (1/nm). Default 50. Do not
            change without strong justification.
        lambda_const : float, optional
            Sigmoid width factor (all-atom default 1.8). Do not change
            without strong justification.
        native_contact_threshold : float, optional
            Distance cutoff (Angstroms) that defines a contact in the
            reference frame. Default is 4.5.
        stride : int, optional
            Use every ``stride``-th frame. Default is 1. May be combined
            with ``weights`` (the weight vector is subsampled with the
            same stride and renormalised internally).
        native_state_reference_frame : int, optional
            Index (into the full, unstrided trajectory) of the frame used to
            define the native state. Default is 0. The reference frame is
            always taken from the full trajectory, so ``stride`` and
            ``weights`` never alter the native-contact definition.
        weights : list or np.ndarray, optional
            Per-frame weights for re-weighted analysis, one entry per
            trajectory frame (``len(weights) == n_frames``), each in
            ``[0, 1]`` and summing to 1. Validated by
            :func:`soursop.ssutils.validate_weights`. Only used when
            ``protein_average=False`` (the per-contact / per-residue
            breakdown); for ``protein_average=True`` see *Raises*. When a
            ``stride`` is given the vector is strided and renormalised so it
            lines up 1:1 with the analysed frames. The reference frame is
            not treated specially - it is analysed (and weighted) like any
            other frame. Default ``False``.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray OR tuple of length 5
            * If ``protein_average=True`` (default): 1D array of length
              ``ceil(n_frames/stride)`` with the per-frame Q value.
            * If ``protein_average=False``: a 5-tuple

              0. ``per_contact_fraction`` - 1D array of length
                 ``N_NATIVE_CONTACTS``; fraction of time each native
                 contact was native-like over the trajectory.
              1. ``native_contact_pairs`` - ``(N_NATIVE_CONTACTS, 2)`` int
                 array; the atom-pair definitions of native contacts.
              2. ``per_residue_contacts`` - dict keyed by ``"RESNAME-RESID"``;
                 each value is a list of fractional-native-contact scores
                 for atoms in that residue. Take the mean per key to get the
                 per-residue Q.
              3. ``ordered_residue_keys`` - the keys of (2) in residue order.
              4. ``res_res_q_matrix`` - ``(n_residues, n_residues)`` array of
                 inter-residue Q values (symmetric).

        Raises
        ------
        SSException
            If ``weights`` is given with ``protein_average=True``
            (frame-averaged Q must be reweighted outside SOURSOP); if the
            weight vector fails validation (wrong length, out of ``[0, 1]``,
            non-finite, or not summing to 1); if any constant cannot be
            coerced to float; if ``native_state_reference_frame`` is not a
            valid frame index; or if the reference frame has no native
            contacts (so Q would be 0/0).

        Example
        -------
        >>> q = protein.get_Q()                          # per-frame Q
        >>> q.mean()
        0.85
        >>> per_c, pairs, per_res, keys, res_res = protein.get_Q(protein_average=False)

        References
        ----------
        Best RB, Hummer G, Eaton WA. Native contacts determine protein
        folding mechanisms in atomistic simulations.
        PNAS 2013. doi:10.1073/pnas.1311599110
        """

        # SET
        n_res = self.n_residues

        # =================================================================
        # STEP 1 - extract the reference frame and define the native state
        # FIRST, completely independent of stride / weights.
        #
        # The reference frame is sliced out of the FULL trajectory, so the
        # native-contact definition and the reference distances r0 can
        # never be perturbed by frame striding or re-weighting (those only
        # ever touch the analysis ensemble built in STEP 2). This is the
        # ONLY role the reference frame plays.
        # =================================================================

        # atom selection (optionally restricted to a sub-region)
        selectionatoms = self.__get_selection_atoms(region, backbone=False, heavy=True)

        if not isinstance(native_state_reference_frame, (int, np.integer)) or not (
            0 <= native_state_reference_frame < self.n_frames
        ):
            raise SSException(
                "native_state_reference_frame must be a frame index in "
                f"[0, {self.n_frames - 1}]; received {native_state_reference_frame!r}"
            )

        # the reference structure (a single frame from the full trajectory)
        native = self.traj.slice(native_state_reference_frame)

        try:
            BETA_CONST = float(beta_const)  # in reciprocal nm (1/nm)
            LAMBDA_CONST = float(lambda_const)  # For all-atom simulations

            # Native contact threshold distance in nm (note param is passed in Angstroms but the calculation
            # happens expecting nanometers so have to update (hence divide by 10). NB: This breaks standard
            # soursop convention and we probably should rescale the various parameters so this works in
            # A instead of bm
            NATIVE_CUTOFF = float(native_contact_threshold) / 10

        except ValueError as e:
            raise SSException(
                f"Could not convert constant into float for setting constants in get_Q().\nSee below:\n\n{e}"
            )

        # native contacts are heavy-atom pairs >3 residues apart and within
        # NATIVE_CUTOFF in the reference structure; r0 is their reference
        # distance. Both come purely from the extracted reference frame.
        heavy_pairs = np.array(
            [
                (i, j)
                for (i, j) in combinations(selectionatoms, 2)
                if abs(
                    native.topology.atom(i).residue.index
                    - native.topology.atom(j).residue.index
                )
                > 3
            ]
        )

        ## NB: This breaks soursop convention of converting nm->A at the site of
        ## where it's calculated.
        if len(heavy_pairs) == 0:
            raise SSException(
                "get_Q(): no heavy-atom pairs more than three residues apart in "
                "the selected region, so no native contacts can be defined."
            )
        heavy_pairs_distances = md.compute_distances(
            native[0], heavy_pairs, periodic=False
        )[0]
        native_contacts = heavy_pairs[heavy_pairs_distances < NATIVE_CUTOFF]
        # with no native contacts Q is 0/0; that used to come back as a
        # NaN array with only a numpy RuntimeWarning
        if len(native_contacts) == 0:
            raise SSException(
                "get_Q(): the reference frame "
                f"{native_state_reference_frame} has no heavy-atom contacts closer "
                f"than {native_contact_threshold} A between residues more than three "
                "apart in the selected region, so Q is undefined. Pick a folded "
                "reference frame, widen the region, or raise native_contact_threshold."
            )
        r0 = md.compute_distances(native[0], native_contacts, periodic=False)

        # =================================================================
        # STEP 2 - now (and only now) resolve the analysis ensemble:
        # apply the frame stride and validate the weights.
        #
        # The weight vector has one entry per trajectory frame
        # (len == n_frames); __check_weights -> ssutils.validate_weights
        # subsamples it with the same stride and renormalises, so it lines
        # up 1:1 with the strided analysis frames. No frame is special-
        # cased: the reference frame's job was done in STEP 1.
        # =================================================================
        weights = self.__check_weights(weights, stride, etol)
        target = self.__get_subtrajectory(self.traj, stride)

        # NB: no superposition here. Q only depends on pairwise distances,
        # which are invariant to rigid-body motion, and prior to 2.0.6 the
        # superpose call silently moved self.traj (when stride == 1 the
        # subtrajectory IS self.traj) which then corrupted any later
        # inter-chain analysis.

        # contact distances across the (strided) analysis ensemble
        r = md.compute_distances(target, native_contacts, periodic=False)

        # If we're just computing the protein average then this returns the Q value for the whole protein on a per-frame basis
        if protein_average:
            if weights is not False:
                raise SSException(
                    "Reweighting for frame averaged should be done with trajectory weights OUTSIDE of SOURSOP"
                )

            q = np.mean(expit(-BETA_CONST * (r - LAMBDA_CONST * r0)), axis=1)

            return q

        else:
            # if the analysis is to be re-weighted use the weights here on
            # a per-frame basis. `weights` is the validated, stride-
            # subsampled, renormalised vector and aligns 1:1 with the
            # strided analysis frames (one weight per frame). The reference
            # frame's only role was defining native_contacts / r0 in
            # STEP 1, so - unlike the old implementation - no frame is
            # dropped here and the weighted average is taken over exactly
            # the same frame set as the unweighted np.mean below.
            if weights is not False:
                q_full = expit(-BETA_CONST * (r - LAMBDA_CONST * r0)).transpose()
                q = np.array([np.average(i, 0, weights) for i in q_full])
            else:
                q = np.mean(expit(-BETA_CONST * (r - LAMBDA_CONST * r0)), axis=0)

            # get the set of unqiue atoms which are involved in native contacts
            unique_native_contact_atoms = np.unique(
                np.hstack(
                    (np.transpose(native_contacts)[0], np.transpose(native_contacts)[1])
                )
            )

            res2at = {}
            res2res = {}

            # for each unqiue atom
            for atom in unique_native_contact_atoms:
                # key residues as "RESNAME-RESID" with SOURSOP's 0-based index
                # (the same indexing as res_res_q_matrix). The key used to be
                # str(residue), i.e. name + PDB resSeq with no dash, which was
                # off by one from the matrix, merged residues sharing a resSeq
                # and crashed on residue names longer than three characters.
                residue = self.topology.atom(atom).residue
                local_res = f"{residue.name}-{residue.index}"

                if local_res not in res2at:
                    res2at[local_res] = []
                    res2res[residue.index] = local_res

                # now for every native contact pair that atom is involved in,
                # associate the fraction of the time it's native with the
                # residue in question.
                for pair_idx in range(0, len(native_contacts)):
                    if atom in native_contacts[pair_idx]:
                        res2at[local_res].append(q[pair_idx])

            # we now have a dictionary where, for each residue, we have the
            # ensemble average fraction of the simulation each atom was making
            # native contacts. Note different residues have different numbers
            # of atoms (obviously...) SO each entry in res2at is going to be
            # a variable length

            # now construct an n-res by n-rex empty matrix
            res_res_matrix = np.zeros((self.n_residues, self.n_residues))
            res_res_matrix_count = np.zeros((n_res, n_res))

            # and for each pair of atoms as identified previously, look up
            # which residue they're from, determine the q score for that pairwise
            # interaction, and increment the associated positions on the nres by
            # nres matrix, keeping count of how many such increments we make in the
            # res_res_matrix_count matrix
            for pair_idx in range(0, len(native_contacts)):
                pair = native_contacts[pair_idx]
                R1 = self.topology.atom(pair[0]).residue.index
                R2 = self.topology.atom(pair[1]).residue.index

                res_res_matrix[R1, R2] = q[pair_idx] + res_res_matrix[R1, R2]
                res_res_matrix[R2, R1] = q[pair_idx] + res_res_matrix[R2, R1]

                res_res_matrix_count[R1, R2] = 1 + res_res_matrix_count[R1, R2]
                res_res_matrix_count[R2, R1] = 1 + res_res_matrix_count[R2, R1]

            # pairwise division accounts for residues with more atoms; safe_count
            # replaces zero entries with 1 to avoid 0/0, those positions are zeroed out by np.where
            safe_count = np.where(res_res_matrix_count != 0, res_res_matrix_count, 1)
            normalized_res_matrix = np.where(
                res_res_matrix_count != 0, res_res_matrix / safe_count, 0.0
            )

            # just as a convenience, build a sorted list of the residues which makes
            # the data a bit easier to play with going forward.
            # sorted() actually sorts; np.sort() returned a new (discarded)
            # array, leaving res2res_keys in dict-insertion order.
            res2res_keys = sorted(res2res.keys())
            sorted_residues = []

            for lk in res2res_keys:
                sorted_residues.append(res2res[lk])

            # finally, return all the things mentioned in the function description (note we nan-to-num
            # to remove all the NaNs from the norlaized res matrix (generated by dividiving by zeor)
            return (
                q,
                native_contacts,
                res2at,
                sorted_residues,
                np.nan_to_num(normalized_res_matrix, 0),
            )

    # ........................................................................
    #
    #
    def get_contact_map(
        self,
        distance_thresh=5.0,
        mode="closest-heavy",
        stride=1,
        weights=False,
        etol=0.0000001,
    ):
        """Inter-residue contact map and per-residue contact-order vector.

        For every pair of residues this returns the fraction of frames in
        which the chosen inter-residue distance is below
        ``distance_thresh``. The companion contact-order vector reduces the
        2D map to a per-residue summary by averaging over the appropriate
        neighbours-excluded denominator. Distances are plain Euclidean
        distances with no minimum-image convention, like every other
        distance in SOURSOP (prior to 2.0.6 this method alone used mdtraj's
        default ``periodic=True``).

        ``i to i``, ``i to i+1``, and ``i to i+2`` pairs are always excluded.
        The residue set is the CA-bearing residues (``resid_with_CA``), so every
        cap (ACE, NME, NH2, FOR) is excluded and row/column ``k`` of the map is
        the ``k``-th CA-bearing residue, as in :meth:`get_distance_map`. Every
        pair of those residues is evaluated, including pairs in different
        mdtraj chains when this ``SSProtein`` spans several (prior to 2.0.6
        inter-chain pairs were silently reported as never in contact).

        Parameters
        ----------
        distance_thresh : float, optional
            Contact threshold in Angstroms. A pair is "in contact" in a given
            frame if its distance under the chosen ``mode`` is below this
            value. Default is 5.0.
        mode : {'closest-heavy', 'ca', 'closest', 'sidechain', 'sidechain-heavy'}, optional
            How the inter-residue distance is defined (the schemes from
            ``mdtraj.compute_contacts``):

            * ``'closest-heavy'`` (default) - closest pair of heavy atoms.
            * ``'ca'`` - alpha-carbon distance.
            * ``'closest'`` - closest pair of any atoms (incl. hydrogens).
            * ``'sidechain'`` - closest pair of sidechain atoms (mdtraj >= 1.8).
            * ``'sidechain-heavy'`` - closest pair of sidechain heavy atoms
              (mdtraj >= 1.8). Raises if any residue is glycine.
        stride : int, optional
            Use every ``stride``-th frame. Default is 1. May be combined
            with ``weights`` (the weight vector is subsampled with the
            same stride and renormalised internally so it aligns with the
            strided frames).
        weights : list or np.ndarray, optional
            Per-frame weights for re-weighted averaging, one entry per
            trajectory frame (``len(weights) == n_frames``), each in
            ``[0, 1]`` and summing to 1. Validated by
            :func:`soursop.ssutils.validate_weights`. When supplied the
            contact map is the deterministic weighted mean of the per-frame
            contact maps over the (strided) frames. Default ``False``.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        tuple of (np.ndarray, np.ndarray)
            ``(contact_map, contact_order)`` where:

            * ``contact_map`` is an ``(N, N)`` matrix of contact fractions
              in ``[0, 1]``.
            * ``contact_order`` is a 1D vector of length ``N`` giving the
              mean fractional contact count per residue, normalised by the
              number of valid partners (residues three or more apart) for
              each residue. On chains of four or five residues the middle
              residues have no valid partner and their entry is ``nan``.

        Raises
        ------
        SSException
            For ``mode='sidechain-heavy'`` when any glycine is present; for
            a sidechain mode when a residue has no sidechain atoms under that
            scheme; for fewer than four CA-bearing residues; or if the weight
            vector fails validation (wrong length, out of ``[0, 1]``,
            non-finite, or not summing to 1).

        Example
        -------
        >>> cmap, corder = protein.get_contact_map()
        >>> cmap.shape
        (92, 92)
        """

        ssutils.validate_keyword_option(
            mode,
            ["closest-heavy", "ca", "closest", "sidechain", "sidechain-heavy"],
            "mode",
        )

        # Validate the weight vector against the FULL trajectory (one
        # weight per trajectory frame, len == n_frames). __check_weights
        # delegates to ssutils.validate_weights, which - for stride > 1 -
        # subsamples (weights[::stride]) and renormalises so the vector
        # lines up 1:1 with the strided frames of `subtraj` below. stride
        # != 1 and weights are now both supported together.
        weights = self.__check_weights(weights, stride, etol)

        # set the distance threshold to a value in nm (we use A by default)
        distance_thresh_in_nm = float(distance_thresh / 10.0)

        # build a substractectory based on the stride argument
        subtraj = self.__get_subtrajectory(self.traj, stride)

        # a single bead has no sidechain to measure from
        if self.__cg_onechain and mode in ("sidechain", "sidechain-heavy"):
            raise SSException(
                f"get_contact_map(mode='{mode}') is not defined for one-bead-per-residue "
                "coarse-grained models: a single bead represents the whole residue. "
                "Use mode='ca' or mode='closest-heavy'."
            )

        # the map is indexed by CA-bearing residue, so select exactly those
        # residues' atoms. Excluding caps by name ('ACE'/'NME', as prior to
        # 2.0.6) left a FOR or NH2 cap in the topology handed to mdtraj, which
        # then allocated a row for it and shifted every other row by one.
        mainchain_atoms = np.concatenate(
            [self.__residue_atom_lookup(r) for r in self.resid_with_CA]
        )

        # compute the contactmap and square-form it (map per frame)
        # CMAP is a [N_FRAMES x N_RES x N_RES] array

        # sidechain-heavy fails for GLY (no heavy sidechain atoms); check explicitly
        # so the behavior is consistent regardless of mdtraj version (older versions
        # raised ValueError; 1.11+ emits a warning and uses sidechain-H instead)
        if mode == "sidechain-heavy":
            gly_atoms = self.topology.select(
                'resname GLY and (not resname "NME") and (not resname "ACE")'
            )
            if len(gly_atoms) > 0:
                msg = "Failed computing contacts. This is likely because one of the residues has a glycine and\nthere are no heavy sidechain residues in glycine. Raising exception..."
                raise SSException(msg)

        # Every pair of CA-bearing residues at least three apart in sequence,
        # given to mdtraj explicitly. With mdtraj's contacts='all' only pairs
        # within the same mdtraj chain were made (so on an SSProtein spanning
        # two chains every inter-chain pair read as "no contact") and residues
        # mdtraj does not recognise as protein (e.g. ASH) were skipped.
        n_ca = len(self.__resid_with_CA)
        if n_ca < 4:
            raise SSException(
                f"get_contact_map() needs at least four CA-bearing residues (only "
                f"pairs three or more residues apart are considered); this chain has {n_ca}"
            )
        pairs = np.array([(i, j) for i in range(n_ca) for j in range(i + 3, n_ca)])

        try:
            # periodic=False, as for every other distance in soursop: chains
            # are expected to be whole. Prior to 2.0.6 this call took mdtraj's
            # default (periodic=True), so on any trajectory carrying a box the
            # contact map alone was built from minimum-image distances - on a
            # chain that spans more than half its box that turned residue pairs
            # 50-70 A apart into 5-30 A "contacts".
            CMAP_nonsquare = md.compute_contacts(
                subtraj.atom_slice(mainchain_atoms),
                contacts=pairs,
                scheme=mode,
                periodic=False,
            )
        except ValueError as e:
            if "zero-size array" in str(e) and mode in ("sidechain", "sidechain-heavy"):
                raise SSException(
                    f"get_contact_map(mode='{mode}'): at least one residue has no "
                    "sidechain atoms under this scheme (a glycine, a two-bead "
                    "coarse-grained glycine, or a residue mdtraj does not recognise "
                    "as protein, e.g. ASH). Use mode='closest-heavy' or 'ca'."
                ) from None
            raise

        CMAP = md.geometry.squareform(CMAP_nonsquare[0], CMAP_nonsquare[1])

        # extract the normalization factor used to compute fractional
        # contacts
        normalization_factor = np.shape(CMAP)[0]

        # the pairs that were actually evaluated (built from the pair list
        # rather than from 'distance != 0' in frame 0)
        MASK = np.zeros((n_ca, n_ca), dtype=int)
        MASK[pairs[:, 0], pairs[:, 1]] = 1
        MASK[pairs[:, 1], pairs[:, 0]] = 1

        # if no weights...
        if weights is False:
            # for each frame set true/false if less than threshold,
            # then convert bools to ints and sum over all frames
            # and finally normalize by the normalization factor. This
            # gives us the _normalized_ contact map (i.e. each element is between 0 and 1)
            normalized_contact_map = (
                np.sum(1 * (CMAP < distance_thresh_in_nm), 0) * MASK
            ) / float(normalization_factor)

        # else, if weights...
        else:
            # Deterministic weighted mean of the per-frame contact maps.
            # `weights` has already been stride-subsampled + renormalised
            # by __check_weights, so it aligns 1:1 with the strided frames
            # of CMAP and sums to 1 - hence no division by a normalization
            # factor here (cf. the unweighted branch above).
            n_frames = CMAP.shape[0]
            normalized_contact_map = np.zeros((CMAP.shape[1], CMAP.shape[1]))
            for fid in range(0, n_frames):
                normalized_contact_map = (
                    normalized_contact_map
                    + (
                        np.ndarray.astype((CMAP[fid] < distance_thresh_in_nm), int)
                        * MASK
                    )
                    * weights[fid]
                )

        # we can further reduce the dimensionality to ask which residues are most involved in contacts with outher
        # residues in general (i.e. without caring about what those residues are). This gives us a normalized
        # contact order.
        n_res = int(np.shape(normalized_contact_map)[0])

        # So this is a kind of funky line, but basically because we don't calculate over distances that are
        # that are
        # i to i
        # i to i-1
        # i to i-2
        # i to i+1
        # i to i+2
        # which means for MOST residues the max possible is n_res-5, but for those at the end and start
        # there is no i-1/i-2 for the 0th residues, so the line below builds a vector that for each residues
        # calculates the TRUE max fractional contacts
        # i.e. the number of partners j with |i - j| >= 3. On chains of four or
        # five residues the middle residues have no such partner, so their
        # contact order is undefined and returned as NaN (previously NaN with
        # a numpy divide-by-zero warning).
        idx = np.arange(n_res)
        contact_order_normalization_vector = np.maximum(0, idx - 2) + np.maximum(
            0, n_res - idx - 3
        )

        normalized_contact_order = np.full(n_res, np.nan)
        has_partner = contact_order_normalization_vector > 0
        normalized_contact_order[has_partner] = (
            np.sum(normalized_contact_map, 0)[has_partner]
            / contact_order_normalization_vector[has_partner]
        )

        return (normalized_contact_map, normalized_contact_order)

    # ........................................................................
    #
    #
    def get_clusters(self, region=None, n_clusters=10, backbone=True, stride=20):
        """Ward hierarchical clustering of conformations by RMSD.

        Builds a strided all-vs-all RMSD matrix and groups frames using
        Ward's agglomerative clustering. The number of clusters
        (``n_clusters``) must be specified up front. The chosen "centroid"
        of each cluster is the member whose summed exponential RMSD weight
        is largest (i.e. the most internally-connected frame).

        Parameters
        ----------
        region : list of length 2, optional
            ``[first_resid, last_resid]`` (inclusive) restricting the atoms
            used for the RMSD calculation. ``None`` (default) uses the full
            chain. Endpoints are handled as in :meth:`get_RMSD`.
        n_clusters : int, optional
            Target number of clusters. Default is 10. Note that the actual
            number of clusters returned may be smaller if some labels are
            never assigned.
        backbone : bool, optional
            If True (default), use only backbone heavy atoms for the RMSD
            (much faster). If False, use every atom in the selection.
        stride : int, optional
            Use every ``stride``-th frame. Default is 20. ``stride=1`` does
            an exact all-vs-all but can be very slow.

        Returns
        -------
        tuple of length 5
            ``(cluster_members, cluster_trajs, cluster_distance_matrices,
            cluster_centroids, cluster_frames)`` where:

            * ``cluster_members`` (list of int): number of frames in each
              cluster.
            * ``cluster_trajs`` (list of ``mdtraj.Trajectory``): one
              sub-trajectory per cluster containing the assigned frames.
            * ``cluster_distance_matrices`` (list of np.ndarray): per-cluster
              all-vs-all RMSD submatrix (Angstroms).
            * ``cluster_centroids`` (list of int): for each cluster, the
              index *within that cluster* of the representative frame.
            * ``cluster_frames`` (list of np.ndarray): frame indices in the
              original trajectory that were assigned to each cluster.

        Example
        -------
        >>> members, trajs, dmats, centroids, frames = protein.get_clusters(n_clusters=5)
        >>> members
        [120, 95, 80, 60, 45]
        """

        self.__check_stride(stride)

        if (
            not isinstance(n_clusters, numbers.Integral)
            or isinstance(n_clusters, bool)
            or n_clusters < 1
        ):
            raise SSException(
                f"n_clusters must be a positive integer; received {n_clusters!r}"
            )

        # build an empty distance matrix
        if self.n_frames % stride == 0:
            distance_dims = int(self.n_frames / stride)
        else:
            distance_dims = int((self.n_frames / stride)) + 1

        # need at least two conformations to build a pairwise distance matrix
        # and cluster; raise a clear error rather than a cryptic scipy one.
        if distance_dims < 2:
            raise SSException(
                f"get_clusters() needs at least 2 frames to cluster, but "
                f"stride={stride} leaves {distance_dims} of {self.n_frames} "
                "frames. Reduce stride."
            )

        distances = np.zeros((distance_dims, distance_dims))

        idx = 0

        # build an all vs. all RMSD matrix based on the parameters provided for every
        # stride-th frame
        for i in range(0, self.n_frames, stride):
            distances[idx] = self.get_RMSD(
                i, stride=stride, region=region, backbone=backbone
            )
            idx = idx + 1

        # CLUSTERING
        # having computed the RMSD distance matrix we do Ward based hierachical clustering
        # and then separate out into n_clusters

        # Cluster on the precomputed pairwise RMSD matrix. scipy's ward()
        # interprets a 2-D input as observation vectors and computes the
        # EUCLIDEAN distance between rows - so passing the square RMSD matrix
        # directly clustered on "RMSD-profile similarity", not on RMSD itself.
        # We must hand ward the condensed (1-D) form of the distance matrix
        # via squareform(). Symmetrise and zero the diagonal first to absorb
        # any floating-point asymmetry in the pairwise RMSDs.
        sym_distances = 0.5 * (distances + distances.transpose())
        np.fill_diagonal(sym_distances, 0.0)
        linkage = scipy.cluster.hierarchy.ward(squareform(sym_distances, checks=False))

        # linkage is the hierachical clustering encoded as a linkage matrix
        labels = scipy.cluster.hierarchy.fcluster(
            linkage, t=n_clusters, criterion="maxclust"
        )

        # get a subtrajectory which corresponds to the trajectory examined
        # in the all vs. all comparison (i.e. a trajectory made of every stride-th
        # frame
        subtraj = self.__get_subtrajectory(self.traj, stride)

        # if we're looking at a region further extract out ONLY the atoms
        # associated with that subregion
        if region is not None:
            selectionatoms = self.__get_selection_atoms(region, backbone)
            subtraj = subtraj.atom_slice(selectionatoms)

        # we now build n_cluster separate trajectories contaning conformations from the clustering
        cluster_trajs = []
        cluster_distance_matricies = []
        cluster_centroids = []
        cluster_members = []
        cluster_frames = []

        # regardless of how many clusters we *think* we should have, extract the number of labeles
        # we'll actually have...
        final_labels = list(set(labels))

        # for each cluster
        for i in final_labels:
            # determine the indices associated with frames which are associated
            # with the i-th cluster
            IDXs = np.where(labels == i)
            IDXs = IDXs[0]
            # frame indices into the original (unstrided) trajectory, as
            # documented; IDXs index the strided frames
            cluster_frames.append(IDXs * stride)

            # record how many frames are associated with the i-th cluster
            cluster_members.append(len(IDXs))

            # create the trajectory and append to the cluster_trajectory list
            cluster_trajs.append(subtraj.slice(IDXs))

            # create the appropriate submatrix
            cluster_distances = np.zeros((len(IDXs), len(IDXs)))

            # initial distances is a subset of the all vs all RMSD distance
            # matrix which now only includes rows associated with the frames
            # from the i-th cluster
            initial_dist = distances[IDXs]

            # for each frame associated with the i-th cluster
            for k in range(0, len(IDXs)):
                # add the full all vs. all set of distances between each of the frames from
                # the i-th cluster and all the other frames from the i-th clster
                cluster_distances[k] = initial_dist[k][IDXs]

            # at this point the cluster_distances matrix is an all vs. all RMSD distance
            # matrix for all the frames in i-th cluster - this effectivly gives you a way
            # to think about how well an RMSD cluster represents those structures
            cluster_distance_matricies.append(cluster_distances)

            # find the frame closest to the cluster centroid; when std==0 all frames are
            # equidistant (single-frame or all-identical cluster) so any index is valid
            std = cluster_distances.std()
            if std == 0:
                cluster_centroids.append(0)
            else:
                cluster_centroids.append(
                    np.exp(-1 * cluster_distances / std).sum(axis=1).argmax()
                )

        return (
            cluster_members,
            cluster_trajs,
            cluster_distance_matricies,
            cluster_centroids,
            cluster_frames,
        )

    # ........................................................................
    #
    #
    def get_inter_residue_COM_distance(
        self, R1, R2, stride=1, weights=False, etol=0.0000001
    ):
        """Per-frame distance between two residues' centres of mass.

        Distances are in Angstroms.

        Parameters
        ----------
        R1 : int
            Resid of the first residue.
        R2 : int
            Resid of the second residue.
        stride : int, optional
            Use every ``stride``-th frame. Default is 1. Must be between 1
            and ``n_frames`` (inclusive); anything else raises.
        weights : array_like or False, optional
            Per-frame re-weighting vector, one entry per trajectory frame
            (``len == n_frames``), validated by
            :func:`soursop.ssutils.validate_weights` (stride-subsampled and
            renormalised to align with the strided frames). ``False``
            (default) returns the per-frame array; if supplied the frame
            axis is collapsed and the scalar deterministic weighted-mean
            distance is returned.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray or float
            If ``weights is False``: 1D array of length
            ``ceil(n_frames / stride)`` with the inter-residue COM distance
            for each (strided) frame. If ``weights`` is supplied: the
            scalar weighted-mean distance. Angstroms.

        Example
        -------
        >>> d = protein.get_inter_residue_COM_distance(5, 45)
        >>> d.mean(), d.std()
        (12.3, 1.1)
        """

        # validate the stride the same way the CA-distance path does, so a
        # zero / negative / oversized stride raises rather than slicing oddly
        self.__check_stride(stride)

        # get COM of the two residues for every stride-th frame
        COM_1 = self.get_residue_COM(R1)[::stride]
        COM_2 = self.get_residue_COM(R2)[::stride]

        # calculate distance
        # note 10* to get angstroms was done at the get_residue_COM level
        distances = np.linalg.norm(COM_1 - COM_2, axis=1)

        # old way
        # d = np.sqrt(np.square(np.transpose(COM_1)[0] - np.transpose(COM_2)[0]) + np.square(np.transpose(COM_1)[1] - np.transpose(COM_2)[1])+np.square(np.transpose(COM_1)[2] - np.transpose(COM_2)[2]))

        # optional deterministic frame re-weighting (collapses frame axis)
        weights = self.__check_weights(weights, stride, etol)
        if weights is False:
            return distances
        return ssutils.weighted_mean(distances, weights)

    # ........................................................................
    #
    #
    def get_inter_residue_COM_vector(self, R1, R2):
        """Per-frame displacement *vector* ``COM(R1) - COM(R2)`` between residue COMs.

        Unlike :meth:`get_inter_residue_COM_distance`, this returns the full
        ``(dx, dy, dz)`` separation rather than its magnitude. The convention
        is ``COM(R1) - COM(R2)``, i.e. the vector that points from residue
        ``R2``'s COM to residue ``R1``'s COM. Units are Angstroms.

        .. note:: Units changed in v0.2.0; prior to that release the vector was
            returned in nanometres.

        Parameters
        ----------
        R1 : int
            Resid of the first residue (the "head" of the vector).
        R2 : int
            Resid of the second residue (the "tail" of the vector).

        Returns
        -------
        np.ndarray
            Array of shape ``(n_frames, 3)`` giving the displacement
            ``COM(R1) - COM(R2)`` in each frame, in Angstroms.

        Example
        -------
        >>> v = protein.get_inter_residue_COM_vector(5, 45)
        >>> v.shape
        (1000, 3)
        """

        COM_1 = self.get_residue_COM(R1)
        COM_2 = self.get_residue_COM(R2)

        # note 10* to get Angstroms is done at the get_residue_COM level
        return COM_1 - COM_2

    # ........................................................................
    #
    #
    def get_inter_residue_atomic_distance(
        self,
        R1,
        R2,
        A1="CA",
        A2="CA",
        mode="atom",
        stride=1,
        weights=False,
        etol=0.0000001,
    ):
        """Per-frame distance between two residues, with mode-dependent semantics.

        For ``mode='atom'`` the distance is between the named atoms ``A1`` of
        residue ``R1`` and ``A2`` of residue ``R2``. For all other modes the
        ``A1``/``A2`` arguments are ignored and the distance is the one
        returned by ``mdtraj.compute_contacts`` under the chosen scheme.

        SOURSOP does no sanity checking on atom names — if a name is invalid,
        an SSException is raised with a hint about likely mistypes.

        Distance is returned in Angstroms.

        Parameters
        ----------
        R1, R2 : int
            Resids of the two residues to measure between.
        A1, A2 : str, optional
            For ``mode='atom'``, the atom names within ``R1`` and ``R2``.
            Defaults are ``'CA'``. Ignored for all other modes.
        mode : {'atom', 'ca', 'closest', 'closest-heavy', 'sidechain', 'sidechain-heavy'}, optional
            * ``'atom'`` (default) - distance between atoms ``A1`` and ``A2``.
            * ``'ca'`` - equivalent to ``mode='atom'``, ``A1=A2='CA'``.
            * ``'closest'`` - closest approach between any atom of R1 and any
              atom of R2 in each frame.
            * ``'closest-heavy'`` - same as ``'closest'`` but ignoring
              hydrogens.
            * ``'sidechain'`` - closest sidechain atom of R1 to closest
              sidechain atom of R2 (requires mdtraj >= 1.8.0).
            * ``'sidechain-heavy'`` - sidechain heavy-atom version
              (requires mdtraj >= 1.8.0). Raises for glycine residues.
        stride : int, optional
            Use every ``stride``-th frame. Default is 1.

        Returns
        -------
        np.ndarray or float
            If ``weights is False``: 1D array of length
            ``ceil(n_frames / stride)`` with the inter-residue distance for
            each (strided) frame. If ``weights`` is supplied: the scalar
            deterministic weighted-mean distance. Angstroms.

        Other Parameters
        ----------------
        weights : array_like or False, optional
            Per-frame re-weighting vector, one entry per trajectory frame
            (``len == n_frames``), validated by
            :func:`soursop.ssutils.validate_weights` and stride-aligned.
            ``False`` (default) returns the per-frame array; if supplied
            the frame axis is collapsed to the scalar weighted mean.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Raises
        ------
        SSException
            If ``mode`` is invalid, an atom name cannot be found in the
            corresponding residue, or the weight vector fails validation.

        Example
        -------
        >>> d = protein.get_inter_residue_atomic_distance(5, 45)               # CA-CA by default
        >>> d_min = protein.get_inter_residue_atomic_distance(5, 45, mode='closest-heavy')
        """

        # check mode keyword is valid
        ssutils.validate_keyword_option(
            mode,
            ["atom", "ca", "closest-heavy", "closest", "sidechain", "sidechain-heavy"],
            "mode",
        )

        # out-of-range resids used to surface as mdtraj selection errors
        self.__check_single_residue(R1)
        self.__check_single_residue(R2)

        ## if mode is atom...
        ##

        if mode == "atom":
            try:
                atom1 = self.__residue_atom_lookup(R1, A1)
                if len(atom1) == 0:
                    raise SSException(
                        f"Unable to find atom [{A1}] in residue R1 ({R1})"
                    )

                TRJ_1 = self.traj.atom_slice(atom1)
                TRJ_1 = self.__get_subtrajectory(TRJ_1, stride)

                atom2 = self.__residue_atom_lookup(R2, A2)
                if len(atom2) == 0:
                    raise SSException(
                        f"Unable to find atom [{A2}] in residue R2 ({R2})"
                    )

                TRJ_2 = self.traj.atom_slice(atom2)
                TRJ_2 = self.__get_subtrajectory(TRJ_2, stride)

                COM_1 = 10 * md.compute_center_of_mass(TRJ_1)
                COM_2 = 10 * md.compute_center_of_mass(TRJ_2)

                #
                distances = np.linalg.norm(COM_1 - COM_2, axis=1)

                # old way
                # distances = np.sqrt(np.square(np.transpose(COM_1)[0] - np.transpose(COM_2)[0]) + np.square(np.transpose(COM_1)[1] - np.transpose(COM_2)[1])+np.square(np.transpose(COM_1)[2] - np.transpose(COM_2)[2]))

            except IndexError as e:
                ssio.exception_message(
                    f"This is likely because one of [{A1}] or [{A2}] is not a valid atom type for the residue in question. Full error printed below\n{e}",
                    e,
                    with_frills=True,
                )

        # if ANY of the other modes are passed
        else:
            # guards that match get_contact_map; without them mdtraj raised
            # raw errors, and sidechain-heavy on a glycine silently fell back
            # to the sidechain hydrogens although the docstring says it raises
            if mode == "ca":
                for label, r in (("R1", R1), ("R2", R2)):
                    if r not in self.__resid_with_CA:
                        raise SSException(
                            f"mode='ca': residue {label} ({r}) has no CA atom (a cap?)"
                        )
            if mode in ("sidechain", "sidechain-heavy"):
                if self.__cg_onechain:
                    raise SSException(
                        f"mode='{mode}' is not defined for one-bead-per-residue "
                        "coarse-grained models: a single bead represents the whole residue"
                    )
                if mode == "sidechain-heavy":
                    for label, r in (("R1", R1), ("R2", R2)):
                        if self.topology.residue(r).name == "GLY":
                            raise SSException(
                                f"mode='sidechain-heavy': residue {label} ({r}) is a "
                                "glycine, which has no heavy sidechain atoms"
                            )
            subtraj = self.__get_subtrajectory(self.traj, stride)
            try:
                distances = (
                    10
                    * md.compute_contacts(
                        subtraj, [[R1, R2]], scheme=mode, periodic=False
                    )[0].ravel()
                )
            except ValueError as e:
                raise SSException(
                    f"mode='{mode}' could not be evaluated between residues {R1} and "
                    f"{R2}: at least one of them has no atoms under this scheme (e.g. a "
                    "glycine or a residue mdtraj does not recognise as protein for the "
                    f"sidechain modes). mdtraj said: {e}"
                ) from None

        # optional deterministic frame re-weighting (collapses frame axis)
        weights = self.__check_weights(weights, stride, etol)
        if weights is False:
            return distances
        return ssutils.weighted_mean(distances, weights)

    # ........................................................................
    #
    #
    def get_residue_mass(self, R1):
        """Total mass of every atom belonging to a residue.

        The mass is summed from each atom's ``element.mass`` as recorded in the
        underlying mdtraj topology, in atomic mass units (g/mol).

        Parameters
        ----------
        R1 : int
            Resid whose mass should be summed.

        Returns
        -------
        float
            Total mass of residue ``R1`` in atomic mass units.

        Raises
        ------
        SSException
            If ``R1`` is not a valid residue index, or if this is a one-bead
            or two-bead coarse-grained chain. Coarse-grained beads are read
            in as placeholder carbon atoms, so their "mass" (12.01 per bead)
            says nothing about the residue.

        Example
        -------
        >>> protein.get_residue_mass(5)   # e.g. leucine
        113.16
        """

        self.__check_single_residue(R1)

        # CG beads carry mdtraj's placeholder element, so summing element
        # masses gives 12.01 or 24.02 for every residue whatever its type
        if self.__cg_onechain or self.__swan:
            raise SSException(
                "get_residue_mass() is not defined for coarse-grained chains: beads are read in as placeholder carbon atoms, so the summed mass (12.01 amu per bead) does not reflect the residue."
            )

        # get the atoms associated with the resite of interest
        res_atoms = self.topology.select(f"resid {R1}")

        totalMass = 0

        for atom in res_atoms:
            totalMass = totalMass + self.topology.atom(atom).element.mass

        return totalMass

    # ........................................................................
    #
    #
    def get_asphericity(
        self, R1=None, R2=None, verbose=True, weights=False, etol=0.0000001
    ):
        """Per-frame asphericity of the chain (or a sub-region).

        Asphericity is a dimensionless shape descriptor computed from the
        eigenvalues of the gyration tensor: it is 0 for a perfectly spherical
        distribution of mass and approaches 1 as the chain becomes
        increasingly extended/rod-like.

        See p. 65 of Andreas Vitalis' thesis (*Probing the Early Stages of
        Polyglutamine Aggregation with Computational Methods*, 2009, WashU)
        for a canonical derivation.

        Parameters
        ----------
        R1 : int, optional
            First residue of the region to consider. ``None`` (default) means
            the first residue in the sequence (including caps).
        R2 : int, optional
            Last residue of the region to consider. ``None`` (default) means
            the last residue in the sequence (including caps).
        verbose : bool, optional
            If True (default), print one status line every 500 frames during
            the gyration-tensor computation.
        weights : array_like or False, optional
            Per-frame re-weighting vector. ``False`` (default) returns the
            per-frame array; if supplied the frame axis is collapsed and the
            scalar deterministic weighted-mean asphericity is returned.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray or float
            Per-frame asphericity (length ``n_frames``), or the scalar
            weighted mean if ``weights`` is supplied.

        Example
        -------
        >>> a = protein.get_asphericity(verbose=False)
        >>> a.mean()
        0.18
        """

        # compute the gyration tensor NOTE that R1 and R2 rationalization are done in
        # the get_gyration_tensor function
        gyration_tensor_vector = self.get_gyration_tensor(R1, R2, verbose=verbose)

        # Vectorised eigenvalues of the (symmetric) per-frame gyration tensors.
        # eigvalsh operates on the whole (n_frames, 3, 3) stack at once and is
        # appropriate because the gyration tensor is real-symmetric. The
        # asphericity depends only on order-independent symmetric polynomials of
        # the eigenvalues, so this reproduces the previous per-frame LA.eig loop.
        EIG = np.linalg.eigvalsh(gyration_tensor_vector)  # (n_frames, 3)
        e0, e1, e2 = EIG[:, 0], EIG[:, 1], EIG[:, 2]
        # Guard the division for degenerate frames (trace == 0, e.g. a single
        # zero-extent bead), matching get_acylindricity / get_prolateness.
        # Previously a bare divide gave 0/0 -> NaN and a RuntimeWarning.
        tr = e0 + e1 + e2
        num = e0 * e1 + e1 * e2 + e2 * e0
        ratio = np.divide(num, np.power(tr, 2), out=np.zeros_like(num), where=tr > 0)
        asph_vector = 1 - 3 * ratio

        # optional deterministic frame re-weighting (collapses frame axis)
        weights = self.__check_weights(weights, 1, etol)
        if weights is False:
            return asph_vector
        return ssutils.weighted_mean(asph_vector, weights)

    # ........................................................................
    #
    #
    def get_acylindricity(
        self,
        R1=None,
        R2=None,
        normalized=True,
        verbose=True,
        weights=False,
        etol=0.0000001,
    ):
        """Per-frame acylindricity of the chain (or a sub-region).

        Acylindricity measures the departure of the mass distribution from
        cylindrical symmetry about its principal (longest) axis. It is computed
        from the gyration-tensor eigenvalues :math:`\\lambda_1 \\le \\lambda_2
        \\le \\lambda_3` as :math:`c = \\lambda_2 - \\lambda_1` (Theodorou &
        Suter, 1985). It is zero for any cylindrically-symmetric distribution
        (a sphere, or a rod/prolate ellipsoid of revolution) and grows as the
        two minor axes become unequal (e.g. for an oblate "disc" or a generic
        triaxial shape). It complements :meth:`get_asphericity`, which reports
        *how* anisotropic a conformation is but not in which way.

        Parameters
        ----------
        R1 : int, optional
            First residue of the region to consider. ``None`` (default) is the
            first residue in the sequence (including caps).
        R2 : int, optional
            Last residue of the region to consider. ``None`` (default) is the
            last residue in the sequence (including caps).
        normalized : bool, optional
            If True (default), return the dimensionless relative acylindricity
            :math:`c / R_g^2 = (\\lambda_2-\\lambda_1)/(\\lambda_1+\\lambda_2+
            \\lambda_3)`. If False, return :math:`c` in Angstrom\\ :sup:`2`.
        verbose : bool, optional
            If True (default), print a status line during the gyration-tensor
            computation.
        weights : array_like or False, optional
            Per-frame re-weighting vector. ``False`` (default) returns the
            per-frame array; if supplied the frame axis is collapsed and the
            scalar deterministic weighted mean is returned.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray or float
            Per-frame acylindricity (length ``n_frames``), or the scalar
            weighted mean if ``weights`` is supplied.

        Example
        -------
        >>> c = protein.get_acylindricity(verbose=False)
        >>> c.mean()
        0.07
        """
        gyration_tensor_vector = self.get_gyration_tensor(R1, R2, verbose=verbose)
        EIG = np.linalg.eigvalsh(gyration_tensor_vector)  # (n_frames, 3), ascending
        e0, e1, e2 = EIG[:, 0], EIG[:, 1], EIG[:, 2]
        c_vector = e1 - e0
        if normalized:
            rg2 = e0 + e1 + e2
            c_vector = np.divide(
                c_vector, rg2, out=np.zeros_like(c_vector), where=rg2 > 0
            )

        weights = self.__check_weights(weights, 1, etol)
        if weights is False:
            return c_vector
        return ssutils.weighted_mean(c_vector, weights)

    # ........................................................................
    #
    #
    def get_prolateness(
        self, R1=None, R2=None, verbose=True, weights=False, etol=0.0000001
    ):
        """Per-frame prolateness (gyration-tensor shape parameter S).

        The shape parameter distinguishes *prolate* (rod- or cigar-like) from
        *oblate* (disc- or pancake-like) conformations - a distinction the
        asphericity cannot make, since both extremes are highly aspherical. It
        is the normalized third invariant of the gyration tensor,

        .. math::
            S = \\frac{27\\,(\\lambda_1-\\bar\\lambda)(\\lambda_2-\\bar\\lambda)
            (\\lambda_3-\\bar\\lambda)}{(\\lambda_1+\\lambda_2+\\lambda_3)^3},
            \\qquad \\bar\\lambda = \\tfrac{1}{3}(\\lambda_1+\\lambda_2+\\lambda_3),

        where :math:`\\lambda_i` are the gyration-tensor eigenvalues. ``S``
        ranges over ``[-0.25, 2]``: ``S = 0`` for a spherically-symmetric
        distribution, ``S > 0`` for prolate shapes (``S = 2`` for an ideal
        rod), and ``S < 0`` for oblate shapes (``S = -0.25`` for an ideal
        disc). Pairing ``S`` with :meth:`get_asphericity` gives a two-parameter
        (magnitude, *nature*) description of conformational shape.

        Parameters
        ----------
        R1 : int, optional
            First residue of the region to consider. ``None`` (default) is the
            first residue in the sequence (including caps).
        R2 : int, optional
            Last residue of the region to consider. ``None`` (default) is the
            last residue in the sequence (including caps).
        verbose : bool, optional
            If True (default), print a status line during the gyration-tensor
            computation.
        weights : array_like or False, optional
            Per-frame re-weighting vector. ``False`` (default) returns the
            per-frame array; if supplied the frame axis is collapsed and the
            scalar deterministic weighted mean is returned.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray or float
            Per-frame prolateness (length ``n_frames``), or the scalar
            weighted mean if ``weights`` is supplied.

        Example
        -------
        >>> S = protein.get_prolateness(verbose=False)
        >>> S.mean()
        0.31
        """
        gyration_tensor_vector = self.get_gyration_tensor(R1, R2, verbose=verbose)
        EIG = np.linalg.eigvalsh(gyration_tensor_vector)  # (n_frames, 3)
        e0, e1, e2 = EIG[:, 0], EIG[:, 1], EIG[:, 2]
        tr = e0 + e1 + e2
        lbar = tr / 3.0
        num = 27.0 * (e0 - lbar) * (e1 - lbar) * (e2 - lbar)
        prol_vector = np.divide(
            num, np.power(tr, 3), out=np.zeros_like(num), where=tr > 0
        )

        weights = self.__check_weights(weights, 1, etol)
        if weights is False:
            return prol_vector
        return ssutils.weighted_mean(prol_vector, weights)

    # ........................................................................
    #
    #
    def get_gyration_tensor(
        self, R1=None, R2=None, verbose=True, weights=False, etol=0.0000001
    ):
        """Per-frame ``3 x 3`` gyration tensor of the chain (or a sub-region).

        The gyration tensor :math:`T_{ab} = (1/N) \\sum_i (r_{i,a} - \\bar r_a)(r_{i,b} - \\bar r_b)`
        is the second moment of the atomic positions about their geometric
        centre :math:`\\bar r`, with every atom weighted equally - the same
        convention as :meth:`get_radius_of_gyration`, so ``trace(T)`` equals
        :math:`R_g^2` frame by frame. Its eigenvalues underlie the shape
        descriptors :meth:`get_asphericity`, :meth:`get_acylindricity` and
        :meth:`get_prolateness`. Units are Angstroms^2. Prior to 2.0.6 the
        moments were taken about the mass-weighted centre of mass instead,
        which made ``trace(T)`` exceed :math:`R_g^2` by the squared
        centroid-COM offset (a relative difference below 1e-3 on all-atom
        chains, and zero on one-bead chains).

        Parameters
        ----------
        R1 : int, optional
            First residue of the region to consider. ``None`` (default) means
            the first residue (including caps).
        R2 : int, optional
            Last residue of the region to consider. ``None`` (default) means
            the last residue (including caps).
        verbose : bool, optional
            If True (default), print one status line every 500 frames.
        weights : array_like or False, optional
            Per-frame re-weighting vector. ``False`` (default) returns the
            per-frame ``(n_frames, 3, 3)`` array; if supplied the frame axis
            is collapsed and a single deterministic weighted-mean ``(3, 3)``
            tensor is returned.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray
            ``(n_frames, 3, 3)`` per-frame tensors, or a single ``(3, 3)``
            weighted-mean tensor if ``weights`` is supplied.

        Example
        -------
        >>> T = protein.get_gyration_tensor(verbose=False)
        >>> T.shape
        (1000, 3, 3)
        """
        (R1, R2, _) = self.__get_first_and_last(R1, R2, withCA=False)

        all_positions_all_frames = self.traj.atom_slice(
            self.topology.select(f"resid {R1} to {R2}")
        )

        n_frames = all_positions_all_frames.n_frames
        n_atoms = all_positions_all_frames.xyz.shape[1]

        ssio.status_message(f"Computing gyration tensor for {n_frames} frames", verbose)

        # Unweighted second moment about the geometric centre of the selected
        # atoms, so that trace(T) is exactly the (equal-weight) Rg^2 that
        # get_radius_of_gyration / mdtraj.compute_rg report. Prior to 2.0.6
        # the moments were taken about the mass-weighted COM, a mixed
        # convention that left trace(T) slightly above Rg^2. Batched einsum
        # keeps peak memory bounded; nm -> Angstrom at the point the values
        # enter soursop, as elsewhere in the package.
        COM = 10.0 * all_positions_all_frames.xyz.mean(axis=1)  # (n_frames, 3)

        gyration_tensor_vector = np.empty((n_frames, 3, 3), dtype=np.float64)

        # batch over frames so peak memory stays bounded on very large trajectories
        _GYR_BATCH = 2000
        for start in range(0, n_frames, _GYR_BATCH):
            sl = slice(start, min(start + _GYR_BATCH, n_frames))
            # (batch, n_atoms, 3) difference of each atom from its frame COM (Angstrom)
            DIF = 10.0 * all_positions_all_frames.xyz[sl] - COM[sl][:, None, :]
            gyration_tensor_vector[sl] = (
                np.einsum("fai,faj->fij", DIF, DIF, optimize=True) / n_atoms
            )

        # optional deterministic frame re-weighting -> single 3x3 tensor
        weights = self.__check_weights(weights, 1, etol)
        if weights is False:
            return gyration_tensor_vector
        return ssutils.weighted_mean(gyration_tensor_vector, weights, axis=0)

    # ........................................................................
    #
    #
    def get_end_to_end_distance(self, mode="COM", weights=False, etol=0.0000001):
        """Per-frame end-to-end distance between the first and last CA residues.

        Caps (ACE / NME) are excluded — the "ends" are the first and last
        residues with a CA atom, so the two modes operate on the same pair of
        residues.

        End-to-end distance is returned in Angstroms.

        Parameters
        ----------
        mode : {'CA', 'COM'}, optional
            * ``'COM'`` (default) - distance between residue centres of mass.
            * ``'CA'`` - distance between alpha-carbon atoms.
        weights : array_like or False, optional
            Per-frame re-weighting vector. ``False`` (default) returns the
            per-frame array; if supplied the scalar deterministic
            weighted-mean end-to-end distance is returned.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray or float
            Per-frame end-to-end distance (length ``n_frames``), or the
            scalar weighted mean if ``weights`` is supplied. Angstroms.

        Example
        -------
        >>> ee = protein.get_end_to_end_distance(mode='CA')
        >>> ee.mean(), ee.std()
        (30.1, 4.4)
        """

        ssutils.validate_keyword_option(mode, ["CA", "COM"], "mode")

        # extract first and last residue that contain CA
        start = self.resid_with_CA[0]
        end = self.resid_with_CA[-1]

        if mode == "CA":
            distance = self.get_inter_residue_atomic_distance(start, end, stride=1)

        elif mode == "COM":
            distance = self.get_inter_residue_COM_distance(start, end, stride=1)

        weights = self.__check_weights(weights, 1, etol)
        if weights is False:
            return distance
        return ssutils.weighted_mean(distance, weights)

    # ........................................................................
    #
    #
    def get_center_of_mass(self, R1=None, R2=None):
        """Per-frame centre of mass of the protein (or a sub-region).

        Returns absolute ``(x, y, z)`` positions in the trajectory's frame of
        reference, in Angstroms.

        .. warning:: Units changed in v0.2.0; prior to that release the values
            were returned in nanometres. This is a breaking change.

        Parameters
        ----------
        R1 : int, optional
            First residue of the region. ``None`` (default) means the first
            residue including caps.
        R2 : int, optional
            Last residue of the region. ``None`` (default) means the last
            residue including caps.

        Returns
        -------
        np.ndarray
            Array of shape ``(n_frames, 3)`` giving the COM ``(x, y, z)`` for
            each frame, in Angstroms.

        Example
        -------
        >>> com = protein.get_center_of_mass()
        >>> com.shape
        (1000, 3)
        """

        (R1_new, R2_new, selection_string) = self.__get_first_and_last(
            R1, R2, withCA=False
        )

        return 10 * md.compute_center_of_mass(
            self.traj.atom_slice(self.topology.select(selection_string))
        )

    # ........................................................................
    #
    #
    def get_radius_of_gyration(self, R1=None, R2=None, weights=False, etol=0.0000001):
        """Per-frame radius of gyration of the chain (or a sub-region).

        :math:`R_g = \\sqrt{(1/N) \\sum_i (r_i - \\bar r)^2}` is the canonical
        polymer-physics measure of overall chain size. It is computed by
        ``mdtraj.compute_rg`` over every atom in the selection (hydrogens
        included), with every atom weighted equally about the geometric
        centre :math:`\\bar r` (mdtraj's default; it is *not* mass-weighted),
        and is returned in Angstroms. It is consistent with
        :meth:`get_gyration_tensor`: ``trace(T)`` equals :math:`R_g^2` frame
        by frame.

        Parameters
        ----------
        R1 : int, optional
            First residue of the region. ``None`` (default) means the first
            residue including caps.
        R2 : int, optional
            Last residue of the region. ``None`` (default) means the last
            residue including caps.
        weights : array_like or False, optional
            Per-frame re-weighting vector (validated by
            :func:`soursop.ssutils.validate_weights`). ``False`` (default)
            returns the unmodified per-frame array. If supplied, the frame
            axis is collapsed and the single deterministic weighted-mean
            :math:`R_g` is returned instead.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray or float
            If ``weights is False``: 1D array of length ``n_frames`` with
            the per-frame :math:`R_g` in Angstroms. If ``weights`` is
            supplied: the scalar weighted-mean :math:`R_g`.

        Example
        -------
        >>> rg = protein.get_radius_of_gyration()
        >>> rg.mean()
        33.4
        """

        (_, _, selection_string) = self.__get_first_and_last(R1, R2, withCA=False)

        # in angstroms (per-frame)
        rg = 10 * md.compute_rg(
            self.traj.atom_slice(self.topology.select(selection_string))
        )

        weights = self.__check_weights(weights, 1, etol)
        if weights is False:
            return rg
        return ssutils.weighted_mean(rg, weights)

    # ........................................................................
    #
    #
    def get_hydrodynamic_radius(
        self,
        R1=None,
        R2=None,
        mode="nygaard",
        alpha1=0.216,
        alpha2=4.06,
        alpha3=0.821,
        distance_mode="CA",
        weights=False,
        etol=0.0000001,
    ):
        """Per-frame apparent hydrodynamic radius :math:`R_h` (in Angstroms).

        Two estimators are available:

        * ``mode='nygaard'`` - empirical Rg-to-Rh conversion of Nygaard et al.
          (2017), equation 7, using the three parameters ``alpha1``,
          ``alpha2``, ``alpha3``. As in the paper, the Rg that enters the
          equation is that of the C-alpha atoms and ``N`` is the number of
          (CA-bearing) residues in the region; prior to 2.0.6 the all-atom
          Rg and a cap-inclusive residue count were used, which biased Rh
          high by a few percent on all-atom chains.
        * ``mode='kr'`` - Kirkwood-Riseman equation (Kirkwood & Riseman 1948),
          :math:`R_h^{-1} = N^{-2} \\sum_{i \\neq j} r_{ij}^{-1}` evaluated per
          frame over the :math:`N` CA-bearing residues of the region,
          recommended for comparison with PFG-NMR-derived :math:`R_h` values
          (Pesce et al. 2022). Prior to 2.0.6 the :math:`N/(N-1)` factor
          implied by the :math:`N^{-2}` prefactor was missing, so ``'kr'``
          values were a fraction :math:`1/N` too small. Note that Pesce et
          al. report the ensemble value as the harmonic mean of the per-frame
          radii, ``1 / np.mean(1 / rh)``, which is slightly below the plain
          mean of the per-frame array returned here.

        Both approximations hold for fully flexible disordered proteins and
        become less accurate for larger / more folded domains.

        Parameters
        ----------
        R1 : int, optional
            First residue of the region (inclusive). ``None`` (default) means
            the first CA-bearing residue.
        R2 : int, optional
            Last residue of the region (inclusive). ``None`` (default) means
            the last CA-bearing residue.
        mode : {'nygaard', 'kr'}, optional
            Which estimator to use. Default is ``'nygaard'``. Both modes work
            on the CA-bearing residues inside the region, so ACE/NME caps
            never contribute. In ``'nygaard'`` mode ``N`` is the number of
            those residues and the Rg is computed from their CA atoms. In
            ``'kr'`` mode the sum runs over every pair of them, and the
            region must contain at least two.
        alpha1, alpha2, alpha3 : float, optional
            Parameters of equation (7) of Nygaard et al. Defaults reproduce
            the published values (0.216, 4.06, 0.821). Ignored for ``mode='kr'``.
        distance_mode : {'CA', 'COM'}, optional
            For ``mode='kr'``, which inter-residue distance to feed into the
            Kirkwood-Riseman sum. Default is ``'CA'``. Ignored for
            ``mode='nygaard'``.
        weights : array_like or False, optional
            Per-frame re-weighting vector. ``False`` (default) returns the
            per-frame array; if supplied the scalar deterministic
            weighted-mean :math:`R_h` is returned.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray or float
            Per-frame :math:`R_h` (length ``n_frames``), or the scalar
            weighted mean if ``weights`` is supplied. Angstroms.

        Raises
        ------
        SSException
            If ``mode`` is invalid, if the residue range is out of bounds, or
            if the region holds fewer than two CA-bearing residues. For
            ``mode='kr'``, also if ``distance_mode`` is invalid. For
            ``mode='nygaard'``, also if the equation gives a non-positive
            Rg/Rh ratio in any frame, which happens for short chains or
            short regions (it would mean a negative or divergent Rh).

        Example
        -------
        >>> rh_nyg = protein.get_hydrodynamic_radius()
        >>> rh_kr  = protein.get_hydrodynamic_radius(mode='kr')
        >>> rh_nyg.mean(), rh_kr.mean()
        (24.1, 23.8)

        References
        ----------
        Nygaard M, Kragelund BB, Papaleo E, Lindorff-Larsen K.
        An Efficient Method for Estimating the Hydrodynamic Radius of
        Disordered Protein Conformations. Biophys J. 2017;113:550-557.

        Kirkwood JG, Riseman J. The Intrinsic Viscosities and Diffusion
        Constants of Flexible Macromolecules in Solution. J Chem Phys.
        1948;16(6):565-573.

        Pesce F et al. Assessment of models for calculating the
        hydrodynamic radius of intrinsically disordered proteins.
        Biophysical Journal. 2022. doi:10.1016/j.bpj.2022.12.013
        """

        # check a valid mode was passed and FREAK OUT if not!
        ssutils.validate_keyword_option(mode, ["nygaard", "kr"], "mode")

        # optional deterministic frame re-weighting (collapses frame axis)
        wv = self.__check_weights(weights, 1, etol)

        # if we're using the nygaard mode
        if mode == "nygaard":
            # Nygaard et al. calibrated equation 7 on the radius of gyration of
            # the C-alpha atoms and on N, the number of residues. Prior to
            # 2.0.6 this branch fed it the all-atom Rg (hydrogens and
            # sidechains included, 5-7% larger than the CA Rg on the bundled
            # fixtures) together with a cap-inclusive N, which biased Rh high.
            (R1_real, R2_real, _) = self.__get_first_and_last(R1, R2, withCA=True)
            region_resids = [r for r in self.resid_with_CA if R1_real <= r <= R2_real]
            # N = 1 makes the denominator N^0.6 - N^0.33 zero
            if len(region_resids) < 2:
                raise SSException(
                    f"The Nygaard hydrodynamic radius needs at least two CA-bearing residues in the selected region, but residues {R1_real}-{R2_real} contain {len(region_resids)}"
                )
            ca_atoms = [self.get_CA_index(r) for r in region_resids]
            rg = 10 * md.compute_rg(self.traj.atom_slice(ca_atoms))
            n_res = len(region_resids)

            # precompute
            N_033 = np.power(n_res, 0.33)
            N_060 = np.power(n_res, 0.60)

            Rg_over_Rh = ((alpha1 * (rg - alpha2 * N_033)) / (N_060 - N_033)) + alpha3

            # For short chains the fitted Rg/Rh ratio crosses zero at Rg values
            # real conformations reach (about 3.4-3.9 A for N = 3-5), giving a
            # negative or divergent Rh. That is outside the equation's range of
            # validity, not a hydrodynamic radius, so refuse rather than return
            # it (the Kirkwood-Riseman estimator has no such limit).
            n_bad = int(np.sum(Rg_over_Rh <= 0))
            if n_bad > 0:
                raise SSException(
                    f"The Nygaard equation is outside its range of validity for this "
                    f"region (N = {n_res} CA-bearing residues): the predicted Rg/Rh ratio "
                    f"is <= 0 in {n_bad} of {len(Rg_over_Rh)} frames, which would give a "
                    "negative or divergent Rh. The Nygaard parameters were calibrated on "
                    "full-length disordered proteins; use mode='kr' for short chains or "
                    "short regions."
                )

            Rh = (1 / Rg_over_Rh) * rg
            if wv is False:
                return Rh
            return ssutils.weighted_mean(Rh, wv)

        # if we're using the Kirkwood-Riseman mode
        elif mode == "kr":
            # resolve the requested region. withCA=True means the defaults are the
            # first and last CA-bearing residues - ACE/NME caps have no CA and so
            # can never enter the sum
            (R1, R2, _) = self.__get_first_and_last(R1, R2, withCA=True)

            # the beads in the Kirkwood-Riseman sum are the CA-bearing residues
            # that lie inside the region. Note that prior to 2.0.6 this branch
            # looped over every CA-bearing residue in the chain and ignored
            # R1/R2 entirely, so a sub-region request silently returned the
            # whole-chain value
            region_resids = [r for r in self.resid_with_CA if R1 <= r <= R2]
            if len(region_resids) < 2:
                raise SSException(
                    f"The Kirkwood-Riseman hydrodynamic radius needs at least two CA-bearing residues in the selected region, but residues {R1}-{R2} contain {len(region_resids)}"
                )

            # accumulate, frame by frame, the sum of inverse distances over every
            # non-redundant residue pair inside the region
            inverse_distance_sum = np.zeros(self.n_frames)
            n_pairs = 0

            for ridx in region_resids:
                # distances from ridx to every CA-bearing residue C-terminal of
                # it, in ascending residue order (one column per partner)
                rij = self.calculate_all_CA_distances(ridx, mode=distance_mode)

                # keep only the partners that also lie inside the region
                partners = [r for r in self.resid_with_CA if r > ridx]
                keep = np.array([r <= R2 for r in partners], dtype=bool)
                if not np.any(keep):
                    continue

                inverse_distance_sum += np.sum(1.0 / rij[:, keep], axis=1)
                n_pairs += int(np.sum(keep))

            # Kirkwood-Riseman: 1/Rh = (1/N^2) sum_{i != j} 1/r_ij over the N
            # beads of the region, evaluated frame by frame. With every
            # unordered pair summed once this is Rh = N^2 / (2 sum_{i<j} 1/r_ij),
            # i.e. N/(N-1) times the inverse of the pair-mean inverse distance.
            # Prior to 2.0.6 that N/(N-1) factor was missing (Rh = 1/<1/r_ij>),
            # which underestimates Rh by a fraction 1/N - about 1% for a
            # 100-residue chain - relative to Kirkwood (1954), Nygaard et al.
            # (2017) and the Pesce et al. (2022) reference implementation this
            # mode exists to reproduce.
            n_beads = len(region_resids)
            Rh = (n_beads**2) / (2.0 * inverse_distance_sum)

            if wv is False:
                return Rh
            return ssutils.weighted_mean(Rh, wv)

    # ........................................................................
    #
    #
    def get_molecular_volume(self, **kwargs):
        """Per-frame molecular volume from the convex hull of atomic positions.

        Computes the volume of ``scipy.spatial.ConvexHull(xyz)`` for each
        frame's atomic coordinates and converts from nm^3 to Angstrom^3.

        Parameters
        ----------
        **kwargs : dict, optional
            Forwarded to ``scipy.spatial.ConvexHull`` (e.g. ``qhull_options``).

        Returns
        -------
        np.ndarray
            1D array of length ``n_frames`` with the per-frame convex-hull
            volume in Angstrom^3.

        Raises
        ------
        SSException
            If the chain has fewer than four atoms/beads, or if Qhull cannot
            build a hull for some frame (e.g. every bead is coplanar).

        Example
        -------
        >>> v = protein.get_molecular_volume()
        >>> v.mean()
        1.45e+05
        """
        NM_TO_ANGSTROM = 1000  # 1000 A^3 / nm^3

        # a 3D hull needs at least four non-coplanar points; a one-bead
        # tripeptide used to surface a raw QhullError
        if self.traj.n_atoms < 4:
            raise SSException(
                f"get_molecular_volume() needs at least four atoms/beads to build a convex hull; this chain has {self.traj.n_atoms}"
            )

        # in angstroms cubued
        volumes = []
        for frame_idx, xyz in enumerate(self.traj.xyz):
            try:
                volumes.append(ConvexHull(xyz, **kwargs).volume)
            except QhullError as e:
                raise SSException(
                    f"get_molecular_volume(): Qhull could not build a convex hull for frame {frame_idx} (the atoms are probably coplanar or collinear): {e}"
                ) from None

        return np.array(volumes) * NM_TO_ANGSTROM

    # ........................................................................
    #
    #
    def get_t(self, R1=None, R2=None, weights=False, etol=0.0000001):
        r"""Per-frame dimensionless size parameter :math:`\langle t \rangle`.

        :math:`\langle t \rangle` is the Vitalis-thesis size parameter
        (Vitalis 2009) that scales the radius of gyration against the contour
        length :math:`L = 3.6 N` (Angstroms). It is dimensionless and useful
        for comparing chains of different lengths. Note that CAMPARI, which
        reports the same quantity, uses per-residue contour lengths (3.64 A
        per amino acid, 2.80 A for ACE, 2.50 A for NME); SOURSOP uses 3.6 A
        for every residue, so on short capped peptides the two differ (by
        about 10% for a capped hexapeptide) and on long chains they agree to
        within about 1%.

        Parameters
        ----------
        R1 : int, optional
            First residue of the region (inclusive). ``None`` (default) means
            the first residue (caps included).
        R2 : int, optional
            Last residue of the region (inclusive). ``None`` (default) means
            the last residue (caps included).
        weights : array_like or False, optional
            Per-frame re-weighting vector (``len == n_frames``), validated
            by :func:`soursop.ssutils.validate_weights`. ``False``
            (default) returns the per-frame array; if supplied the frame
            axis is collapsed and the scalar deterministic weighted-mean
            :math:`\langle t \rangle` is returned.

        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray or float
            Per-frame :math:`\langle t \rangle` (length ``n_frames``), or
            the scalar weighted mean if ``weights`` is supplied.

        Notes
        -----
        Both the contour length ``L = 3.6 N`` and the exponent use ``N`` equal
        to the number of residues in the selected region (``R2 - R1 + 1``), so
        the default call uses ``n_residues``. Prior to 2.0.6 the whole-chain
        ``n_residues`` was used even for a sub-region.

        Example
        -------
        >>> t = protein.get_t()
        >>> t.mean()
        2.4

        References
        ----------
        Vitalis, A. (2009). Probing the Early Stages of Polyglutamine
        Aggregation with Computational Methods (R. Pappu, ed.)
        [Ph.D. thesis from Washington University in St. Louis].
        """

        # first get the instantanoues RG
        rg = self.get_radius_of_gyration(R1, R2)

        # N is the number of residues in the selected region (n_residues,
        # caps included, for the default region)
        (R1_real, R2_real, _) = self.__get_first_and_last(R1, R2, withCA=False)
        n_res = R2_real - R1_real + 1
        c_length = n_res * 3.6

        # next define the exponent
        exponent = 4.0 / (np.power(n_res, 0.3333))

        # define a function which returns the instantaneous t value for
        # a given rg
        def inst_t(i):
            return 2.5 * np.power((1.75 * (i / (c_length))), exponent)

        # compile into a vectorized version
        K = np.vectorize(inst_t)

        # per-frame t
        t = K(rg)

        # optional deterministic frame re-weighting (collapses frame axis)
        weights = self.__check_weights(weights, 1, etol)
        if weights is False:
            return t
        return ssutils.weighted_mean(t, weights)

    # ........................................................................
    #
    #
    def get_angles(self, angle_name):
        """Per-frame backbone or sidechain dihedral angles for every applicable residue.

        Computes the named dihedral using the corresponding mdtraj helper
        (``compute_phi``, ``compute_psi``, ..., ``compute_chi5``) and converts
        the result to degrees. The first call for a given ``angle_name`` is
        memoised so repeated calls are essentially free.

        Parameters
        ----------
        angle_name : {'phi', 'psi', 'omega', 'chi1', 'chi2', 'chi3', 'chi4', 'chi5'}
            Dihedral to compute. ``chi3``-``chi5`` only exist for residues
            with long sidechains (Arg, Lys, Met, etc.), so the result will
            contain fewer entries than ``n_residues``.

        Returns
        -------
        list of [list_of_mdtraj_atoms, np.ndarray]
            A two-element list:

            * ``[0]`` is a list-of-lists; each sub-list holds the four
              ``mdtraj.Atom`` objects that define one dihedral.
            * ``[1]`` is an array of shape ``(n_dihedrals, n_frames)`` of the
              per-frame angles in degrees.

        Raises
        ------
        SSException
            If ``angle_name`` is not one of the eight allowed strings, if
            this is a one-bead-per-residue or two-bead (CA/CB) coarse-grained
            chain (which has no dihedrals to compute), or if a backbone
            dihedral is requested for a chain of two or more residues that
            has no N/CA/C backbone.

        Example
        -------
        For a protein with two arginine residues:

        >>> chi5 = protein.get_angles('chi5')
        >>> chi5[0][1]                  # atoms defining 2nd arginine's chi5
        >>> chi5[1][1]                  # per-frame chi5 angles for that residue
        """

        # two-bead models carry only CA/CB beads, so the N/C/O backbone
        # atoms (phi/psi/omega) and sidechain heavy atoms (chi1-chi5) needed to
        # define these dihedrals do not exist.
        if self.__swan:
            raise SSException(
                "get_angles() is not defined for two-bead (CA/CB) coarse-grained models: backbone (phi/psi/omega) and sidechain (chi1-chi5) dihedrals require N/C/O backbone and sidechain heavy atoms that the CA/CB representation does not contain."
            )

        # a single bead per residue has no dihedrals at all; mdtraj returns
        # empty arrays for these, which used to propagate silently
        if self.__cg_onechain:
            raise SSException(
                "get_angles() is not defined for one-bead-per-residue coarse-grained models: there are no backbone or sidechain atoms from which to build a dihedral."
            )

        # check input ketword selector
        ssutils.validate_keyword_option(
            angle_name,
            ["chi1", "chi2", "chi3", "chi4", "chi5", "phi", "psi", "omega"],
            "angle_name",
        )

        # construct the selector dictionary - enables mapping of an angle name to an internal function
        selector = {
            "phi": md.compute_phi,
            "omega": md.compute_omega,
            "psi": md.compute_psi,
            "chi1": md.compute_chi1,
            "chi2": md.compute_chi2,
            "chi3": md.compute_chi3,
            "chi4": md.compute_chi4,
            "chi5": md.compute_chi5,
        }

        if angle_name not in self.__all_angles:
            # compute all phi angles
            fx = selector[angle_name]
            tmp = fx(self.traj)

            # extract out atomic indices and angles
            atoms = tmp[0]
            angles = np.rad2deg(tmp[1].transpose())

            # sanity check
            if len(atoms) != len(angles):
                raise SSException(
                    "ERROR: This is a bug in how angle selection happens in get_angles - please open an Issue on GitHub"
                )

            # a backbone dihedral exists for any chain of two or more
            # residues with a real N/CA/C backbone, so an empty result means
            # the backbone is missing (e.g. an unrecognised two-bead model)
            # rather than that there is nothing to report
            if (
                angle_name in ("phi", "psi", "omega")
                and len(atoms) == 0
                and len(self.__resid_with_CA) >= 2
            ):
                raise SSException(
                    f"get_angles(): no {angle_name} dihedrals could be built for this chain, which means it lacks the N/CA/C backbone atoms they need. For a two-bead CA/CB model pass swan_trajectory=True to SSTrajectory (or swan=True to SSProtein)."
                )

            all_atom_names = []
            for res_atoms in atoms:
                local_atom_names = []

                for atom_idx in res_atoms:
                    local_atom_names.append(self.traj.topology.atom(atom_idx))
                all_atom_names.append(local_atom_names)

            self.__all_angles[angle_name] = [all_atom_names, _readonly(angles)]

        # the angle array is cached read-only; hand back fresh lists so a
        # caller editing them cannot corrupt the cache
        atoms, angles = self.__all_angles[angle_name]
        return [[list(quad) for quad in atoms], angles]

    # ........................................................................
    #
    #
    def __ca_position_cache(self, stride):
        """Return a closure ``r -> 10*COM`` of residue ``r``'s CA atom over
        the strided frames, computed once per residue (per-call cache).

        This reproduces, byte-for-byte, the CA branch of
        ``get_inter_residue_atomic_distance`` (mode='atom', A1=A2='CA'):
        the same ``__residue_atom_lookup`` -> ``atom_slice`` ->
        ``__get_subtrajectory`` -> ``10*md.compute_center_of_mass``
        sequence. The only difference is the per-residue result is cached,
        so an O(n^2) pair loop performs O(n) CA-COM computations instead
        of O(n^2). Lazy caching also preserves the exact first-error
        location and message for a residue lacking a CA atom.
        """
        cache = {}

        def _ca(r):
            if r not in cache:
                atom = self.__residue_atom_lookup(r, "CA")
                if len(atom) == 0:
                    raise SSException(f"Unable to find atom [CA] in residue {r}")
                TRJ = self.traj.atom_slice(atom)
                TRJ = self.__get_subtrajectory(TRJ, stride)
                cache[r] = 10 * md.compute_center_of_mass(TRJ)
            return cache[r]

        return _ca

    # ........................................................................
    #
    #
    def get_internal_scaling(
        self,
        R1=None,
        R2=None,
        mode="COM",
        mean_vals=False,
        stride=1,
        weights=False,
        etol=0.0000001,
        verbose=True,
    ):
        """Internal scaling profile: sequence separation vs. inter-residue distance.

        For every sequence separation :math:`|i-j|` from 0 to ``R2-R1``, this
        method collects the inter-residue distances of every pair at that
        separation across every frame. The result is the raw material for an
        internal-scaling plot — a foundational polymer-physics observable for
        IDPs and IDRs (Mao et al. 2013; Pappu et al. 2008).

        ACE / NME peptide caps are excluded. (Note: this differs from CAMPARI,
        which includes them.)

        Distances are in Angstroms.

        Parameters
        ----------
        R1 : int, optional
            First residue of the region. ``None`` (default) means the first
            CA-bearing residue.
        R2 : int, optional
            Last residue of the region. ``None`` (default) means the last
            CA-bearing residue.
        mode : {'COM', 'CA'}, optional
            * ``'COM'`` (default) - distances between residue centres of mass.
            * ``'CA'`` - distances between alpha-carbon atoms.
        mean_vals : bool, optional
            If True, the per-separation distances are reduced to their mean
            before being returned. If False (default), every individual
            inter-residue distance is kept (useful for plotting the full
            distribution).
        stride : int, optional
            Use every ``stride``-th frame. Default is 1. Larger values are
            recommended for long trajectories of large proteins.
        weights : list or np.ndarray, optional
            Per-frame weights for re-weighted averaging. Default ``False``
            means uniform weighting. Weights are only meaningful with
            ``mean_vals=True`` (a re-weighted distribution cannot be returned
            as a flat array), so passing weights with ``mean_vals=False``
            raises. Combined with ``stride`` the weights are subsampled and
            renormalised (see :func:`soursop.ssutils.validate_weights`).
        etol : float, optional
            Tolerance for the weights-sum-to-one check. Default ``1e-7``.
        verbose : bool, optional
            If True (default), print one status line per sequence separation.

        Returns
        -------
        tuple of (list, list)
            ``(seq_sep, distances)`` where:

            * ``seq_sep`` is a list of integer sequence separations
              ``[0, 1, ..., R2-R1]``.
            * If ``mean_vals=True``, ``distances`` is a list of per-separation
              mean distances (one float per separation) - the mean, not the
              root-mean-square (see :meth:`get_internal_scaling_RMS`).
            * If ``mean_vals=False`` (default), ``distances`` is a list of 1D
              arrays — one array per separation containing every individual
              inter-residue distance at that separation.

        Example
        -------
        >>> sep, mean_d = protein.get_internal_scaling(mean_vals=True, verbose=False)
        >>> # plot sep vs mean_d for an internal-scaling profile

        References
        ----------
        Mao AH, Lyle N, Pappu RV. Describing sequence-ensemble
        relationships for intrinsically disordered proteins. Biochem J.
        2013;449:307-318.

        Pappu RV, Wang X, Vitalis A, Crick SL. A polymer-physics
        perspective on driving forces and mechanisms for protein
        aggregation. Arch Biochem Biophys. 2008;469:132-141.

        Notes
        -----
        Computational cost scales rapidly with chain length; consider
        increasing ``stride`` for trajectories of long proteins.
        """

        # check stride is ok
        self.__check_stride(stride)

        # check weights are correct; with a stride the weights are subsampled
        # and renormalised to match the strided frames, exactly as in
        # get_internal_scaling_RMS (prior to 2.0.6 this combination raised,
        # and weights=None was mistaken for a real weight vector)
        weights = self.__check_weights(weights, stride, etol)

        # check mode is OK
        ssutils.validate_keyword_option(mode, ["CA", "COM"], "mode")

        # process the R1/R2 to set the positions
        out = self.__get_first_and_last(R1, R2, withCA=True)
        R1 = out[0]
        R2 = out[1]
        self.__check_CA_endpoints(R1, R2, "get_internal_scaling")

        max_seq_sep = (R2 - R1) + 1

        # if chain is too short...
        if max_seq_sep < 1:
            return ([], [])

        # Deterministic re-weighting: a re-weighted ensemble *distribution*
        # cannot be represented as a flat per-frame array, so weights are
        # only meaningful when reducing to a mean.
        if (weights is not False) and (mean_vals is False):
            raise SSException(
                "get_internal_scaling(): mean_vals=False is incompatible with "
                "weights - a re-weighted distribution cannot be returned as a "
                "flat per-frame array. Use mean_vals=True, or "
                "get_internal_scaling_RMS()."
            )

        seq_sep_distances = []
        seq_sep_weights = []
        seq_sep_vals = []

        # Hoist the per-residue CA position out of the O(n^2) pair loop.
        # get_inter_residue_atomic_distance recomputes each residue's CA
        # center-of-mass from scratch on every call; caching it per
        # residue is byte-identical but O(n) rather than O(n^2).
        if mode == "CA":
            _ca = self.__ca_position_cache(stride)

        for seq_sep in range(0, max_seq_sep):
            ssio.status_message(
                f"Internal Scaling - on sequence separation {seq_sep} of {max_seq_sep - 1}",
                verbose,
            )

            tmp = []
            tmp_w = []
            seq_sep_vals.append(seq_sep)
            for pos in range(0, max_seq_sep - seq_sep):
                # define the two positions
                A = R1 + pos
                B = R1 + pos + seq_sep

                # get the distance for every stride-th frame between those two positions using either the CA
                # mode or the COM mode
                if mode == "CA":
                    # byte-identical to get_inter_residue_atomic_distance(A, B, stride=stride)
                    distance = np.linalg.norm(_ca(A) - _ca(B), axis=1)

                elif mode == "COM":
                    distance = self.get_inter_residue_COM_distance(A, B, stride=stride)

                tmp = np.concatenate((tmp, distance))

                # deterministic re-weighting: pool the (validated, per-frame)
                # weights alongside the distances rather than stochastically
                # resampling. The unweighted path is untouched.
                if weights is not False:
                    tmp_w = np.concatenate((tmp_w, weights))

            seq_sep_distances.append(tmp)
            if weights is not False:
                seq_sep_weights.append(tmp_w)

        if mean_vals:
            if weights is not False:
                mean_is = [
                    ssutils.weighted_mean(d, w / np.sum(w))
                    for d, w in zip(seq_sep_distances, seq_sep_weights)
                ]
            else:
                mean_is = [np.mean(i) for i in seq_sep_distances]
            return (seq_sep_vals, mean_is)
        else:
            return (seq_sep_vals, seq_sep_distances)

    # ........................................................................
    #
    #
    def get_internal_scaling_RMS(
        self,
        R1=None,
        R2=None,
        mode="COM",
        stride=1,
        weights=False,
        etol=0.0000001,
        verbose=True,
    ):
        """Root-mean-square internal scaling profile: separation vs. RMS distance.

        Like :meth:`get_internal_scaling` but reports
        :math:`\\sqrt{\\langle r_{ij}^2 \\rangle}` for each sequence
        separation — the formally correct order parameter for polymer-physics
        analyses (Mao et al. 2013; Pappu et al. 2008). ACE / NME caps are
        excluded. Distances in Angstroms.

        Parameters
        ----------
        R1 : int, optional
            First residue of the region. ``None`` (default) means the first
            CA-bearing residue.
        R2 : int, optional
            Last residue of the region. ``None`` (default) means the last
            CA-bearing residue.
        mode : {'COM', 'CA'}, optional
            * ``'COM'`` (default) - distances between residue centres of mass.
            * ``'CA'`` - distances between alpha-carbon atoms.
        stride : int, optional
            Use every ``stride``-th frame. Default is 1.
        weights : list or np.ndarray, optional
            Per-frame weights for re-weighted averaging. Default ``False``.
        etol : float, optional
            Tolerance for the weights-sum-to-one check. Default ``1e-7``.
        verbose : bool, optional
            If True (default), print one status line per sequence separation.

        Returns
        -------
        tuple of (list, list)
            ``(seq_sep, rms_distance)`` where ``seq_sep`` is the list of
            integer separations and ``rms_distance`` is the corresponding
            list of RMS inter-residue distances in Angstroms.

        Example
        -------
        >>> sep, rms = protein.get_internal_scaling_RMS(verbose=False)
        >>> import numpy as np
        >>> # log-log fit of rms vs sep recovers the apparent scaling exponent
        >>> nu, _ = np.polyfit(np.log(sep[1:]), np.log(rms[1:]), 1)

        References
        ----------
        Mao AH, Lyle N, Pappu RV. Describing sequence-ensemble
        relationships for intrinsically disordered proteins. Biochem J.
        2013;449:307-318.

        Pappu RV, Wang X, Vitalis A, Crick SL. A polymer-physics
        perspective on driving forces and mechanisms for protein
        aggregation. Arch Biochem Biophys. 2008;469:132-141.
        """

        # validate weights here (get_internal_scaling no longer accepts
        # weights with mean_vals=False); the raw per-pair distance pools
        # are always computed unweighted and then reduced.
        w = self.__check_weights(weights, stride, etol)

        # compute the non RMS internal scaling behaviour (unweighted pools)
        (seq_sep_vals, seq_sep_distances) = self.get_internal_scaling(
            R1=R1,
            R2=R2,
            mode=mode,
            mean_vals=False,
            stride=stride,
            weights=False,
            etol=etol,
            verbose=verbose,
        )

        # calculate RMS for each distance
        if w is False:
            mean_is = [np.sqrt(np.mean(i * i)) for i in seq_sep_distances]
        else:
            # each separation's distance pool is n_pairs copies of a
            # len(w) per-pair block; tile + renormalise the validated
            # weights to match and take the deterministic weighted RMS.
            n_w = len(w)
            mean_is = []
            for i in seq_sep_distances:
                i = np.asarray(i)
                if i.size == 0 or n_w == 0 or (i.size % n_w) != 0:
                    mean_is.append(np.sqrt(np.mean(i * i)))
                    continue
                pooled = np.tile(w, i.size // n_w)
                pooled = pooled / np.sum(pooled)
                mean_is.append(ssutils.weighted_rms(i, pooled))

        return (seq_sep_vals, mean_is)

    # ........................................................................
    #
    def get_scaling_exponent(
        self,
        inter_residue_min=15,
        end_effect=5,
        n_bootstrap=200,
        confidence_interval=95.0,
        mode="COM",
        num_fitting_points=40,
        fraction_of_points=0.5,
        fraction_override=False,
        etol=0.0000001,
        stride=1,
        weights=False,
        verbose=True,
    ):
        """Fit the apparent polymer scaling exponent and prefactor by loglog regression.

        Fits the homopolymer scaling relationship
        :math:`\\sqrt{\\langle r_{ij}^2 \\rangle} = A_0 |i-j|^{\\nu_{app}}`
        to the internal-scaling profile of the chain. The exponent
        :math:`\\nu_{app}` ("nu-app") reports on solvent quality and the
        prefactor :math:`A_0` captures chain stiffness / segment volume.

        Uncertainties are estimated by a frame-level bootstrap. The frames
        are resampled with replacement ``n_bootstrap`` times (the *same*
        frame resample applied across every sequence separation, so the
        chain-wide correlation structure is preserved and the frame - not
        the individual residue pair - is treated as the independent
        sampling unit). Each resample is re-fit to give a distribution of
        ``nu`` / ``A0`` (reported as a percentile confidence interval), and
        the per-separation spread of the resampled :math:`\\log` RMS values
        gives the standard error used as the denominator of a genuine
        reduced chi-squared.

        .. note::
            The frame bootstrap treats frames as independent draws. If the
            trajectory frames are temporally correlated (i.e. sampled faster
            than the conformational autocorrelation time) the standard
            errors are under-estimated and the reduced chi-squared is
            correspondingly inflated; pre-stride the trajectory (or pass
            ``stride``) to roughly decorrelate frames for a more honest
            error.

        .. note::
            Despite the precision of the fit, ``nu_app`` and ``A0`` are
            *qualitative* metrics subject to finite-chain-size effects, and
            are most rigorously interpreted for genuine homopolymers. For
            heteropolymers consider :meth:`get_polymer_scaled_distance_map`
            which avoids the homopolymer assumption.

        Parameters
        ----------
        inter_residue_min : int, optional
            Number of short sequence separations dropped from the fit: pairs
            with ``|i-j| <= inter_residue_min`` are excluded, so the smallest
            separation that enters the fit is ``inter_residue_min + 1``. This
            avoids the short-distance regime where local steric effects
            dominate. Default is 15.
        end_effect : int, optional
            Number of the largest sequence separations dropped from the fit
            (the ``|i-j|`` values closest to the chain length, which are
            carried by only a handful of pairs at the chain ends). Default is
            5. ``0`` disables the trimming entirely.
        n_bootstrap : int, optional
            Number of frame-level bootstrap resamples used to estimate the
            ``nu`` / ``A0`` confidence interval and the per-separation
            standard errors. Default is 200. If there are fewer than two
            frames (after striding) no bootstrap is possible and the
            confidence bounds / reduced chi-squared are returned as ``nan``.
            With ``weights``, resamples that contain only zero-weight frames
            (whose RMS is undefined) are discarded, so slightly fewer than
            ``n_bootstrap`` resamples may be used.
        confidence_interval : float, optional
            Width (in percent) of the bootstrap confidence interval reported
            for ``nu`` and ``A0``. Default is 95.0 (i.e. the 2.5th and
            97.5th percentiles of the bootstrap distribution).
        mode : {'COM', 'CA'}, optional
            Distance type. ``'COM'`` (default) is preferred — CA-CA tends to
            inflate the apparent profile.
        num_fitting_points : int, optional
            Maximum number of loglog points used in the linear fit, spaced
            evenly in log(separation) from the first to the last separation
            of the fit region (both ends included; prior to 2.0.6 the largest
            separations were never reached). Separations that map onto the
            same point are used once, so the actual count can be smaller.
            Must be at least 3. Default is 40.
        fraction_of_points : float, optional
            When ``fraction_override`` is True, this fraction (in ``(0, 1]``)
            of the valid sequence separations is used instead of
            ``num_fitting_points``. If the chain is too short to provide
            ``num_fitting_points`` points and ``fraction_override`` is
            False, every valid separation is used (a fraction of 1.0).
            Default is 0.5.
        fraction_override : bool, optional
            If True, always use ``fraction_of_points`` and ignore
            ``num_fitting_points``. Default is False.
        etol : float, optional
            Tolerance for the weights-sum-to-one check. Default ``1e-7``.
        stride : int, optional
            Use every ``stride``-th frame. Default is 1.
        weights : list or np.ndarray, optional
            Per-frame weights for re-weighted averaging. Default ``False``.
        verbose : bool, optional
            If True (default), print status updates during the
            internal-scaling pass.

        Returns
        -------
        list of length 10
            ``(best_nu, best_A0, nu_ci_low, nu_ci_high, A0_ci_low,
            A0_ci_high, redchi_fit_region, redchi_all_points,
            fit_region_data, all_points_data)`` where:

            * ``best_nu``, ``best_A0`` - point estimates from the full fit.
            * ``nu_ci_low``, ``nu_ci_high`` - lower/upper bounds of the
              ``confidence_interval``% bootstrap confidence interval on
              ``nu`` (``nan`` if the bootstrap could not be run). Likewise
              ``A0_ci_low`` / ``A0_ci_high`` for ``A0``.
            * ``redchi_fit_region`` - reduced chi^2 on the points used in
              the linear fit (loglog-uniform), using the bootstrap standard
              error of each :math:`\\log` RMS point as the per-point
              uncertainty (``nan`` if the bootstrap could not be run).
            * ``redchi_all_points`` - reduced chi^2 across every separation
              in the fit region (i.e. after ``inter_residue_min`` and
              ``end_effect`` trimming), not only the log-spaced fit points.
            * ``fit_region_data`` - shape ``(2, K)``; row 0 is sequence
              separation, row 1 is RMS distance for the fit points.
            * ``all_points_data`` - shape ``(3, M)``; row 0 is sequence
              separation, row 1 is observed RMS distance, row 2 is the
              best-fit prediction, for every separation in the fit region.

        Raises
        ------
        SSException
            If ``fraction_of_points`` is not in ``(0, 1]``, if
            ``num_fitting_points`` is below 3, if ``inter_residue_min`` or
            ``end_effect`` is negative, if ``confidence_interval`` is not in
            ``(0, 100)``, or if too few points remain to fit a line
            (``< 3``).

        Example
        -------
        >>> import numpy as np
        >>> np.random.seed(42)   # error bootstrap consumes the RNG
        >>> result = protein.get_scaling_exponent(verbose=False)
        >>> nu, A0 = result[0], result[1]
        """

        # check weights are OK
        weights = self.__check_weights(weights, stride, etol)

        # check mode is OK
        ssutils.validate_keyword_option(mode, ["CA", "COM"], "mode")

        # compute max |i-j| distance being used...
        first = self.resid_with_CA[0]
        last = self.resid_with_CA[-1]
        max_separation = (last - first) + 1

        for label, value in (
            ("inter_residue_min", inter_residue_min),
            ("end_effect", end_effect),
        ):
            if (
                not isinstance(value, numbers.Integral)
                or isinstance(value, bool)
                or value < 0
            ):
                raise SSException(
                    f"{label} must be a non-negative integer; received {value!r}"
                )

        # the separations are 1 .. max_separation - 1; the fit region drops the
        # first inter_residue_min and the last end_effect of them. (The count
        # used to be one too high.)
        n_valid = (max_separation - 1) - (end_effect + inter_residue_min)
        if n_valid < 3:
            raise SSException(
                f"Only {max(n_valid, 0)} sequence separations remain once inter_residue_min "
                f"({inter_residue_min}) and end_effect ({end_effect}) are applied - "
                "cannot fit a straight line. Reduce them or use a longer chain."
            )

        if not fraction_override and (
            not isinstance(num_fitting_points, numbers.Integral)
            or num_fitting_points < 3
        ):
            raise SSException(
                f"num_fitting_points must be an integer of at least 3; received {num_fitting_points!r}"
            )

        #  if we're not using fraction override check the number of points requested makes sense given sequence length
        if not fraction_override and n_valid < num_fitting_points:
            # fall back to every valid separation
            fraction_of_points = 1.0
            ssio.warning_message(
                f"For scaling exponent calculation, sequence not long enough to use {num_fitting_points} points (only {n_valid} valid positions once end effects and low |i-j| are accounted for), switching to using every valid separation ({n_valid} points)"
            )

            fraction_override = True

        if fraction_override:
            if not 0.0 < fraction_of_points <= 1.0:
                raise SSException(
                    "Using fraction_overide to define the number of points to fit in the linear loglog analysis, but fraction_of_points must lie in (0, 1]"
                )
            # again note int to round down here
            num_fitting_points = int(fraction_of_points * n_valid)
            if num_fitting_points < 3:
                raise SSException("Less than three points - cannot fit a straight line")
            if num_fitting_points < 10:
                ssio.warning_message(
                    f"Scaling fit has only {num_fitting_points} points - likely finite size effects!"
                )

        # validate the requested confidence-interval width
        if not 0.0 < confidence_interval < 100.0:
            raise SSException(
                "confidence_interval must be a percentage in the open "
                f"interval (0, 100), got {confidence_interval}"
            )

        seq_sep_vals = []
        seq_sep_RMS_distance = []

        # Per-separation bootstrap RMS distances: seq_sep_boot_RMS[k] is a
        # length-n_bootstrap array of RMS distances for the k-th sequence
        # separation, one value per frame-resample. These drive BOTH the
        # nu / A0 confidence interval and the per-point standard errors used
        # in the reduced chi-squared. The frame-resample index matrix
        # (boot_frames) is generated once - lazily, on the first separation,
        # once the strided frame count is known - so the SAME resample is
        # applied across every separation (preserving the chain-wide
        # correlation structure; the frame is the independent sampling unit).
        seq_sep_boot_RMS = []
        boot_frames = None
        do_bootstrap = n_bootstrap is not None and n_bootstrap >= 2

        # Hoist the per-residue CA position out of the O(n^2) pair loop.
        # get_inter_residue_atomic_distance recomputes each residue's CA
        # center-of-mass from scratch on every call; caching it per
        # residue is byte-identical but O(n) rather than O(n^2). The
        # hoist consumes no RNG, so the np.random error-bootstrap below
        # sees an identical stream and its output is unchanged.
        if mode == "CA":
            _ca = self.__ca_position_cache(stride)

        # for each possible sequence separation  (|i-j| value)
        for seq_sep in range(1, max_separation):
            ssio.status_message(
                f"Internal Scaling - on sequence separation {seq_sep} of {max_separation}",
                verbose,
            )

            tmp_rows = []
            seq_sep_vals.append(seq_sep)

            # collect the per-frame distance vector for every residue pair at
            # this sequence separation: one row per (A, B) pair, one column
            # per (strided) frame.
            for pos in range(0, max_separation - seq_sep):
                # define the two positions
                A = first + pos
                B = first + pos + seq_sep

                if mode == "CA":
                    # byte-identical to get_inter_residue_atomic_distance(A, B, stride=stride)
                    distance = np.linalg.norm(_ca(A) - _ca(B), axis=1)

                elif mode == "COM":
                    distance = self.get_inter_residue_COM_distance(A, B, stride=stride)

                tmp_rows.append(np.asarray(distance, dtype=np.float64))

            # shape (n_pairs, n_frames). ravel() reproduces the old flattened
            # ordering (all frames of pair 0, then pair 1, ...) exactly, so the
            # point-estimate RMS below is numerically unchanged.
            dist_2d = np.array(tmp_rows)
            n_pairs = dist_2d.shape[0]
            sq = dist_2d * dist_2d

            # point-estimate RMS distance for this separation
            if weights is not False:
                wn = np.tile(weights, n_pairs)
                wn = wn / np.sum(wn)
                seq_sep_RMS_distance.append(ssutils.weighted_rms(dist_2d.ravel(), wn))
            else:
                seq_sep_RMS_distance.append(np.sqrt(np.mean(sq)))

            if not do_bootstrap:
                continue

            # build the frame-resample index matrix once, now that the strided
            # frame count is known (need >= 2 frames to resample).
            n_fr = dist_2d.shape[1]
            if boot_frames is None:
                if n_fr < 2:
                    do_bootstrap = False
                    continue
                boot_frames = np.random.randint(0, n_fr, size=(n_bootstrap, n_fr))
                # with weights, a resample made only of zero-weight frames has
                # no defined RMS (0/0) and used to turn every interval into
                # NaN; such resamples are dropped
                if weights is not False:
                    has_weight = (
                        np.asarray(weights, dtype=np.float64)[boot_frames].sum(axis=1)
                        > 0
                    )
                    boot_frames = boot_frames[has_weight]
                    if boot_frames.shape[0] < 2:
                        do_bootstrap = False
                        continue

            # Vectorised bootstrap RMS over all resamples for this separation.
            # Each residue pair (row) is weighted equally; frames (columns) are
            # weighted by the optional per-frame weight vector. Because every
            # pair shares the same frame axis, the (pair, frame) mean collapses
            # to a frame-wise reduction that we then index by boot_frames.
            if weights is not False:
                w_per_frame = np.asarray(weights, dtype=np.float64)
                ws = (sq * w_per_frame).sum(axis=0)  # sum_pairs w*d^2 -> (n_frames,)
                num = ws[boot_frames].sum(axis=1)  # (n_bootstrap,)
                den = n_pairs * w_per_frame[boot_frames].sum(axis=1)
                rms_boot = np.sqrt(num / den)
            else:
                col_mean_sq = sq.mean(axis=0)  # mean over pairs -> (n_frames,)
                rms_boot = np.sqrt(col_mean_sq[boot_frames].mean(axis=1))

            seq_sep_boot_RMS.append(rms_boot)

        # sub-select the region of the curve we actually fit: drop the
        # short-separation steric regime and the chain-end regime. Note
        # [a:-0] is an empty slice, so end_effect=0 must map to a None end.
        end_slice = -end_effect if end_effect > 0 else None
        seq_sep_vals = seq_sep_vals[inter_residue_min:end_slice]
        seq_sep_RMS_distance = seq_sep_RMS_distance[inter_residue_min:end_slice]

        ## next find indices for evenly spaced points in logspace. This whole section
        # leads to the identification of the indices in logspaced_idx, which are the
        # list indices that will give evenly spaced points when plotted in log space
        y_data = np.log(seq_sep_vals)
        y_data_offset = y_data - y_data[0]
        # K evenly spaced targets that include both ends of the fit region.
        # The spacing used to be L / K with targets 0 .. K-1, so the top 1/K of
        # the log range (the largest separations) was never fitted, even with
        # end_effect=0.
        interval = y_data_offset[-1] / (num_fitting_points - 1)
        integer_vals = y_data_offset / interval

        logspaced_idx = []
        for i in range(0, num_fitting_points):
            [local_ix, _] = sstools.find_nearest(integer_vals, i)
            if local_ix in logspaced_idx:
                continue
            else:
                logspaced_idx.append(local_ix)

        # finally using those evenly-spaced log indices we extract out new lists
        # that have values which will be evenly spaced in logspace.
        fitting_separation = [seq_sep_vals[i] for i in logspaced_idx]
        fitting_distances = [seq_sep_RMS_distance[i] for i in logspaced_idx]

        # fit the homopolymer power law in log-log space
        log_sep_fit = np.log(fitting_separation)
        out = np.polyfit(log_sep_fit, np.log(fitting_distances), 1)
        nu_best = out[0]
        logR0_best = out[1]
        R0_best = np.exp(out[1])

        ## >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
        ## Bootstrap-derived parameter confidence interval and per-point
        ## standard errors -> a dimensionally consistent reduced chi-squared.
        nu_ci_low = nu_ci_high = A0_ci_low = A0_ci_high = np.nan
        reduced_chi_squared_fitting = np.nan
        reduced_chi_squared_all = np.nan

        if do_bootstrap and len(seq_sep_boot_RMS) > 0:
            # (n_sep, n_bootstrap), aligned to the sub-selected fit region
            boot_RMS = np.array(seq_sep_boot_RMS)[inter_residue_min:end_slice]
            log_boot = np.log(boot_RMS)

            # se_log[k] is the bootstrap standard error of log(RMS) at the
            # k-th separation - the proper, dimensionless denominator for the
            # reduced chi-squared of the log-log fit (same space as the fit
            # residual). This replaces the earlier linear-space variance,
            # which was dimensionally inconsistent.
            se_log = log_boot.std(axis=1, ddof=1)

            # parameter CI: re-fit every frame-resample over the same
            # log-spaced fit region (np.polyfit vectorises over the columns),
            # then take percentiles of the resulting nu / A0 distributions.
            log_boot_fit = log_boot[logspaced_idx, :]  # (n_fit, n_bootstrap)
            coeffs = np.polyfit(log_sep_fit, log_boot_fit, 1)  # (2, n_bootstrap)
            nu_boot = coeffs[0]
            A0_boot = np.exp(coeffs[1])
            lower_p = (100.0 - confidence_interval) / 2.0
            upper_p = 100.0 - lower_p
            nu_ci_low, nu_ci_high = np.percentile(nu_boot, [lower_p, upper_p])
            A0_ci_low, A0_ci_high = np.percentile(A0_boot, [lower_p, upper_p])

            # reduced chi-squared using the bootstrap SE as the per-point
            # uncertainty. Points with zero SE (no spread) are dropped and
            # the degrees-of-freedom count adjusted, avoiding division by zero.
            def _reduced_chi2(sep_vals, rms_vals, se):
                resid = np.log(rms_vals) - (nu_best * np.log(sep_vals) + logR0_best)
                ok = se > 0
                dof = int(np.sum(ok)) - 2
                if dof <= 0:
                    return np.nan
                return float(np.sum((resid[ok] / se[ok]) ** 2) / dof)

            reduced_chi_squared_fitting = _reduced_chi2(
                np.array(fitting_separation),
                np.array(fitting_distances),
                se_log[logspaced_idx],
            )
            reduced_chi_squared_all = _reduced_chi2(
                np.array(seq_sep_vals), np.array(seq_sep_RMS_distance), se_log
            )

        return [
            nu_best,
            R0_best,
            nu_ci_low,
            nu_ci_high,
            A0_ci_low,
            A0_ci_high,
            reduced_chi_squared_fitting,
            reduced_chi_squared_all,
            np.vstack((np.array(fitting_separation), np.array(fitting_distances))),
            np.vstack(
                (
                    seq_sep_vals,
                    seq_sep_RMS_distance,
                    sstools.powermodel(seq_sep_vals, nu_best, R0_best),
                )
            ),
        ]

    # ........................................................................
    #
    #
    def get_all_SASA(
        self,
        probe_radius=1.4,
        mode="residue",
        stride=20,
        weights=False,
        etol=0.0000001,
        forcefield=None,
    ):
        """Solvent-accessible surface area (SASA) per residue or per atom.

        Internally uses mdtraj's Shrake-Rupley implementation (Golden-Spiral
        algorithm). Results are memoised per ``(stride, mode, probe_radius,
        forcefield)`` combination so repeated calls with the same parameters
        are free.

        SASA is returned in Angstroms^2; ``probe_radius`` is in Angstroms.
        Because the calculation is expensive the default ``stride`` is 20.

        **Coarse-grained chains.** On a one-bead-per-residue chain every bead
        is written as a carbon ``CA`` atom, so mdtraj would give a glycine and a
        tryptophan bead the same 1.7 Angstrom radius - which is not a useful
        approximation when the models' actual bead diameters span 4.5 to 8.5
        Angstroms. SOURSOP therefore requires the ``forcefield`` keyword (or the
        :attr:`cg_forcefield` property) on these chains, and computes SASA with
        that model's own per-residue bead sizes. Bead radius is taken as
        ``sigma/2``, where sigma is the model's diagonal pair sigma (i.e. the
        bead diameter). See ``ssdata.CG_FORCEFIELDS`` for the supported models.

        Parameters
        ----------
        probe_radius : float, optional
            Solvent probe radius in Angstroms. Default 1.4 (water).
        mode : {'residue', 'atom', 'sidechain', 'backbone', 'all'}, optional
            Granularity:

            * ``'residue'`` (default) - per-residue SASA, shape ``(n_frames_strided, n_residues)``.
            * ``'atom'`` - per-atom SASA, shape ``(n_frames_strided, n_atoms)``.
            * ``'sidechain'`` - per-residue SASA summed over sidechain atoms
              (excluding the backbone hydrogens H/HA/HA2/HA3, the N-terminal
              amine hydrogens H1/H2/H3 and the C-terminal carboxylate oxygens
              OXT/OT1/OT2/OC1/OC2, which mdtraj's 'sidechain' selector
              includes; prior to 2.0.6 only H/HA/HA2/HA3 were excluded).
            * ``'backbone'`` - per-residue SASA summed over backbone atoms
              (including those same hydrogens and terminal oxygens, which
              mdtraj's 'backbone' selector excludes).
            * ``'all'`` - returns a 3-tuple of (residue, sidechain, backbone)
              arrays. All three are ``(n_frames_strided, n_CA_residues)``
              and are column-aligned, i.e. column ``k`` of each array refers
              to residue ``resid_with_CA[k]``. Note this means the residue
              array in ``mode='all'`` excludes ACE/NME caps, whereas
              ``mode='residue'`` on its own returns every residue including
              caps (prior to 2.0.6 the residue array in ``'all'`` was the
              full cap-inclusive array, so the columns did not line up on
              capped chains).

            On one-bead-per-residue coarse-grained chains only ``'residue'``
            and ``'atom'`` are meaningful (and are equivalent); the
            sidechain/backbone modes raise.
        stride : int, optional
            Use every ``stride``-th frame. Default is 20.
        weights : array_like or False, optional
            Per-frame re-weighting vector, one entry per trajectory frame
            (``len == n_frames``); it is subsampled with ``stride`` and
            renormalised internally. ``False`` (default) returns the per-frame array
            (and uses the memo cache). If supplied, the strided frame axis
            is collapsed and the deterministic weighted-mean SASA is
            returned (not cached).
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.
        forcefield : str or None, optional
            Coarse-grained force field whose bead sizes should be used, e.g.
            ``'mpipi-gg'`` (see ``ssdata.CG_FORCEFIELDS``). Required on
            one-bead-per-residue chains unless :attr:`cg_forcefield` has been
            set, and must be ``None`` on all-atom chains. Default is ``None``,
            which falls back to :attr:`cg_forcefield`.

        Returns
        -------
        np.ndarray or tuple of np.ndarray
            See ``mode`` description. All arrays are in Angstroms^2. If
            ``weights`` is supplied the frame axis is collapsed (e.g.
            ``(n_residues,)`` for ``mode='residue'``; a 3-tuple of such
            arrays for ``mode='all'``).

        Raises
        ------
        SSException
            If this is a one-bead-per-residue chain and no force field was
            supplied; if a force field is supplied for a chain that is not
            one-bead-per-residue; or if a sidechain/backbone mode is requested
            for a one-bead-per-residue chain.

        Example
        -------
        >>> sasa = protein.get_all_SASA(mode='residue', stride=10)
        >>> sasa.mean(axis=0)   # mean per-residue SASA across frames

        >>> # one-bead-per-residue coarse-grained ensemble
        >>> sasa = protein.get_all_SASA(mode='residue', forcefield='mpipi-gg')
        """

        ## >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
        ## internal function
        def get_sasa_based_on_type(basis, passed_mode):
            # per-atom areas in A^2, and the column of each atom
            all_areas = basis[0] * 100
            column_of_atom = {int(a): k for k, a in enumerate(basis[1])}

            # The residue is partitioned by atom NAME: backbone is N/CA/C/O plus
            # the backbone hydrogens, the N-terminal amine hydrogens and the
            # C-terminal carboxylate oxygens; sidechain is every other atom of
            # the residue. mdtraj's 'backbone'/'sidechain' keywords used
            # previously also require mdtraj to recognise the residue as
            # protein, so residues such as ASH, KAC or KM1 got a sidechain SASA
            # of zero (and sidechain + backbone != residue). Prior to 2.0.6 the
            # terminal hydrogens/oxygens were also counted as sidechain.
            backbone_names = {"N", "CA", "C", "O"} | set(_BACKBONE_EXTRA_ATOM_NAMES)

            residue_SASA = []
            n_frames_local = all_areas.shape[0]
            for i in self.resid_with_CA:
                atoms = [
                    a.index
                    for a in self.topology.residue(i).atoms
                    if (a.name in backbone_names) == (passed_mode == "backbone")
                ]
                if len(atoms) == 0:
                    per_res = np.zeros(n_frames_local)
                else:
                    cols = [column_of_atom[a] for a in atoms]
                    per_res = all_areas[:, cols].sum(axis=1)
                residue_SASA.append(per_res)

            return np.array(residue_SASA).transpose()
            ## >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

        ##
        ## START OF ACTUAL FUNCTION
        ##

        # validate input mode
        ssutils.validate_keyword_option(
            mode, ["residue", "atom", "backbone", "sidechain", "all"], "mode"
        )

        # resolve which coarse-grained force field (if any) applies, falling
        # back to the object-level default
        if forcefield is None:
            forcefield = self.cg_forcefield

        if forcefield is not None:
            forcefield = self.__validate_cg_forcefield(forcefield)

        # two-bead (CA/CB) beads are also read in as carbon atoms, so they all
        # get mdtraj's 1.7 A carbon radius; the numbers are self-consistent but
        # say little about real residue accessibility
        if self.__swan:
            SSWarning(
                "get_all_SASA() on a two-bead (CA/CB) coarse-grained chain: every bead is "
                "given mdtraj's 1.7 Angstrom carbon radius, so the SASA values do not "
                "reflect residue size and are only meaningful for relative comparisons "
                "within this model."
            )

        if self.__cg_onechain:
            # a CG bead is not a carbon atom, and silently pretending it is
            # gives every residue the same 1.7 A radius - so insist the model
            # is named rather than quietly returning meaningless numbers
            if forcefield is None:
                raise SSException(
                    "This is a one-bead-per-residue coarse-grained chain, so SASA cannot be "
                    "computed without knowing the bead sizes: every bead is written as a "
                    "carbon 'CA' atom and would otherwise be given the same 1.7 Angstrom "
                    "van der Waals radius. Pass the model whose bead sizes should be used, "
                    "e.g. get_all_SASA(forcefield='mpipi-gg'), or set it once for this "
                    "protein with `protein.cg_forcefield = 'mpipi-gg'`. Bead radii are taken "
                    f"as sigma/2. Valid options are: {', '.join(CG_FORCEFIELDS)}"
                )

            if mode in ["sidechain", "backbone", "all"]:
                raise SSException(
                    f"get_all_SASA(mode='{mode}') is not defined for one-bead-per-residue "
                    "coarse-grained chains: a single bead represents the whole residue, so "
                    "there is no backbone/sidechain decomposition to make. Use "
                    "mode='residue' (or the equivalent mode='atom')."
                )

        elif forcefield is not None:
            raise SSException(
                f"A coarse-grained force field ('{forcefield}') was supplied, but this chain "
                "is not a one-bead-per-residue coarse-grained chain, so per-residue bead "
                "sizes do not apply and the force field would be silently ignored. Remove "
                "the `forcefield` argument (and clear `cg_forcefield` if it is set) to use "
                "mdtraj's atomic van der Waals radii. Note that two-bead (CA/CB) models are "
                "not covered by the coarse-grained bead-size tables either."
            )

        # optional deterministic frame re-weighting. The weights are
        # validated against the STRIDED frame axis (the validator applies
        # the stride + renormalises). The memoisation cache is only used
        # for the unweighted path so cached results stay byte-identical.
        wv = self.__check_weights(weights, stride, etol)

        # build a specific memoized name for this request. The force field is
        # part of the key so results computed with different bead sizes cannot
        # collide.
        memoized_name = f"SASA_{stride}_{mode}_{probe_radius}_{forcefield}"

        # return already computed SASA is available...
        if wv is False and memoized_name in self.__SASA_saved:
            return self.__SASA_saved[memoized_name]

        # downsample based on the stride
        target = self.__get_subtrajectory(self.traj, stride)

        # on a coarse-grained chain we hand mdtraj a throwaway view of the
        # trajectory in which each residue type carries its own element, plus
        # the matching per-element bead radii (see __build_cg_sasa_trajectory)
        cg_radii = None
        if self.__cg_onechain:
            target, cg_radii = self.__build_cg_sasa_trajectory(target, forcefield)

        # 100* to convert from nm^2 to A^2, and *0.1 for probe radius to convert from A to nm
        if mode == "residue":
            return_data = 100 * md.shrake_rupley(
                target,
                mode="residue",
                probe_radius=probe_radius * 0.1,
                change_radii=cg_radii,
            )

        if mode == "atom":
            return_data = 100 * md.shrake_rupley(
                target,
                mode="atom",
                probe_radius=probe_radius * 0.1,
                change_radii=cg_radii,
            )

        if mode == "sidechain" or mode == "backbone" or mode == "all":
            # run calculation for on the whole trajectory
            basis = md.shrake_rupley(
                target, mode="atom", probe_radius=probe_radius * 0.1, get_mapping=True
            )

            # extract sidechains
            if mode == "sidechain" or mode == "all":
                SC_SASA = get_sasa_based_on_type(basis, "sidechain")

            # extract backbone
            if mode == "backbone" or mode == "all":
                BB_SASA = get_sasa_based_on_type(basis, "backbone")

            if mode == "all":
                ALL_SASA = 100 * md.shrake_rupley(
                    target, mode="residue", probe_radius=probe_radius * 0.1
                )

                # restrict to CA-bearing residues so the residue array lines
                # up column-for-column with the sidechain/backbone arrays
                # (which are only ever built over resid_with_CA). On an
                # uncapped chain this is a no-op.
                ALL_SASA = ALL_SASA[:, self.resid_with_CA]

            if mode == "sidechain":
                return_data = SC_SASA

            if mode == "backbone":
                return_data = BB_SASA

            if mode == "all":
                return_data = (ALL_SASA, SC_SASA, BB_SASA)

        # unweighted: cache + return exactly as before (byte-identical)
        if wv is False:
            # cached and returned by reference, so read-only
            if isinstance(return_data, tuple):
                return_data = tuple(_readonly(x) for x in return_data)
            else:
                return_data = _readonly(return_data)
            self.__SASA_saved[memoized_name] = return_data
            return return_data

        # weighted: collapse the (strided) frame axis; do not cache
        if mode == "all":
            return tuple(ssutils.weighted_mean(x, wv, axis=0) for x in return_data)
        return ssutils.weighted_mean(return_data, wv, axis=0)

    # ........................................................................
    #
    #
    def get_site_accessibility(
        self,
        input_list,
        probe_radius=1.4,
        mode="residue_type",
        stride=20,
        weights=False,
        etol=0.0000001,
        forcefield=None,
    ):
        """Mean & std SASA for selected residue types or specific residue indices.

        Under ``mode='residue_type'``, ``input_list`` is interpreted as
        canonical three-letter residue names and every matching residue in
        the chain is summarised. Under ``mode='resid'`` the input is treated
        as a list of explicit residue indices.

        Useful for comparing accessibility of chemically-equivalent residues
        at different positions in the chain.

        Parameters
        ----------
        input_list : list
            Either:

            * three-letter residue names, e.g. ``['TRP', 'TYR', 'GLN']``
              (when ``mode='residue_type'``).
            * residue indices, e.g. ``[1, 2, 3, 4]`` (when ``mode='resid'``).
        probe_radius : float, optional
            Solvent probe radius in Angstroms. Default 1.4 (water).
        mode : {'residue_type', 'resid'}, optional
            How to interpret ``input_list``. Default ``'residue_type'``.
        stride : int, optional
            Use every ``stride``-th frame. Default is 20.
        weights : array_like or False, optional
            Per-frame re-weighting vector, one entry per trajectory frame
            (``len == n_frames``); it is subsampled with ``stride`` and
            renormalised internally. ``False`` (default) gives the ordinary mean/std
            (byte-identical to before); if supplied the per-residue
            ``[mean, std]`` is the deterministic weighted mean and weighted
            (population) std.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.
        forcefield : str or None, optional
            Coarse-grained force field whose bead sizes should be used; see
            :meth:`get_all_SASA`. Required on one-bead-per-residue chains
            unless :attr:`cg_forcefield` has been set. Default ``None``.

        Returns
        -------
        dict
            Keys are ``"RESNAME-RESID"`` strings, where ``RESID`` is the
            0-based SOURSOP residue index (not the PDB residue number); each
            value is ``[mean_SASA, std_SASA]`` in Angstroms^2.

        Raises
        ------
        SSException
            If ``input_list`` contains a residue name not in the canonical
            20 + caps set when ``mode='residue_type'``, or if the force field
            is inconsistent with the resolution of the chain (see
            :meth:`get_all_SASA`).

        Example
        -------
        >>> protein.get_site_accessibility(['LEU', 'VAL'])
        {'LEU-5': [42.1, 6.0], 'LEU-12': [55.4, 8.3], 'VAL-21': [38.0, 5.5], ...}
        """

        ## First check mode is valid and then sanity check input
        ssutils.validate_keyword_option(mode, ["residue_type", "resid"], "mode")

        # empty list of residues we're going to examine (resids)
        resid_list = []

        # if we're in 'residue_type' mode
        if mode == "residue_type":
            ## First check all the passed residue types are valid...
            # set the list of valid residues to the 20 AAs + the caps
            for res in input_list:
                if res not in ALL_VALID_RESIDUE_NAMES:
                    raise SSException(
                        f"Error: Tried to use get_site_accessibility in 'residue_type' mode but residue {res} not found in list of valid residues {ALL_VALID_RESIDUE_NAMES}"
                    )

            # get AA list and convert into an ordered list of each
            # AA residue type
            SEQS = self.get_amino_acid_sequence(numbered=False)

            # initialze the empty idx
            idx = 0

            # this cyles over each amino acid in the sequences and, if that amino acid is one of the ones
            # we're interested in adds the index of that residues to the resid_list
            for res in SEQS:
                if res in input_list:
                    resid_list.append(idx)
                idx = idx + 1

        # if we're in resid mode
        elif mode == "resid":
            resid_list = list(input_list)
            for r in resid_list:
                self.__check_single_residue(r)

        # next compute ALL SASA for all residues (need the full protein based SASA
        ALL_SASA = np.transpose(
            self.get_all_SASA(
                stride=stride, probe_radius=probe_radius, forcefield=forcefield
            )
        )

        # keys are "RESNAME-RESID" with RESID the 0-based SOURSOP residue
        # index (the same index passed in with mode='resid'). Prior to 2.0.6
        # the number was the PDB resSeq, which disagreed with the input
        # index and could repeat across chains in a multi-chain SSProtein,
        # silently overwriting entries
        resnames = self.get_amino_acid_sequence(numbered=False)

        # optional deterministic frame re-weighting (validated against the
        # strided frame axis used by get_all_SASA)
        wv = self.__check_weights(weights, stride, etol)

        return_data = {}
        for i in resid_list:
            key = f"{resnames[i]}-{i}"
            if wv is False:
                return_data[key] = [np.mean(ALL_SASA[i]), np.std(ALL_SASA[i])]
            else:
                return_data[key] = [
                    ssutils.weighted_mean(ALL_SASA[i], wv),
                    ssutils.weighted_std(ALL_SASA[i], wv),
                ]

        return return_data

    # ........................................................................
    #
    #
    def get_regional_SASA(
        self,
        R1,
        R2,
        probe_radius=1.4,
        stride=20,
        weights=False,
        etol=0.0000001,
        forcefield=None,
    ):
        """Mean total SASA summed over a contiguous residue range.

        Calls :meth:`get_all_SASA` (whose result is memoised) and sums the
        time-averaged per-residue SASA values from ``R1`` to ``R2-1``. Note
        the SASA *must* be computed on the full protein first because atoms
        outside the region can occlude region atoms.

        Unlike most SOURSOP region arguments, ``R2`` here is *exclusive*
        (Python-slice style), so ``get_regional_SASA(R1, R2)`` covers one
        residue fewer than ``get_radius_of_gyration(R1, R2)``.

        SASA is returned in Angstroms^2.

        Parameters
        ----------
        R1 : int
            First residue of the region (inclusive).
        R2 : int
            Residue one past the end of the region (exclusive); the last
            residue included is ``R2 - 1``.
        probe_radius : float, optional
            Solvent probe radius in Angstroms. Default 1.4 (water).
        stride : int, optional
            Use every ``stride``-th frame. Default is 20.
        weights : array_like or False, optional
            Per-frame re-weighting vector, one entry per trajectory frame
            (``len == n_frames``); it is subsampled with ``stride`` and
            renormalised internally. ``False`` (default) is byte-identical to before;
            if supplied each residue's time-average is the deterministic
            weighted mean before summing.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.
        forcefield : str or None, optional
            Coarse-grained force field whose bead sizes should be used; see
            :meth:`get_all_SASA`. Required on one-bead-per-residue chains
            unless :attr:`cg_forcefield` has been set. Default ``None``.

        Returns
        -------
        float
            Sum over residues ``[R1, R2)`` of the time-averaged per-residue
            SASA in Angstroms^2.

        Raises
        ------
        SSException
            If ``0 <= R1 < R2 <= n_residues`` does not hold, or if the force
            field is inconsistent with the resolution of the chain (see
            :meth:`get_all_SASA`).

        Example
        -------
        >>> protein.get_regional_SASA(5, 25)
        2150.6
        """

        # R2 is exclusive here (documented), so the valid range is
        # 0 <= R1 < R2 <= n_residues; anything else used to give an
        # IndexError or a silent 0
        for label, value in (("R1", R1), ("R2", R2)):
            if isinstance(value, bool) or not isinstance(value, numbers.Integral):
                raise SSException(
                    f"get_regional_SASA(): {label} must be an integer residue index; received {value!r}"
                )
        if not (0 <= R1 < R2 <= self.n_residues):
            raise SSException(
                f"get_regional_SASA() needs 0 <= R1 < R2 <= n_residues "
                f"(R2 is exclusive); received R1={R1}, R2={R2} for a chain of "
                f"{self.n_residues} residues"
            )

        # NOTE - we HAVE to compute SASA over the full ensemble to take into acount
        # atoms OUTSIDE the region getting in the way of the regional SASA
        total = self.get_all_SASA(
            stride=stride, probe_radius=probe_radius, forcefield=forcefield
        )

        total = np.transpose(total)

        # optional deterministic frame re-weighting (validated against the
        # strided frame axis used by get_all_SASA)
        wv = self.__check_weights(weights, stride, etol)

        regional_SASA = 0
        for i in range(R1, R2):
            if wv is False:
                regional_SASA = regional_SASA + np.mean(total[i])
            else:
                regional_SASA = regional_SASA + ssutils.weighted_mean(total[i], wv)

        # return the mean sum of SASA for all atoms
        return regional_SASA

    # ........................................................................
    #
    #
    def get_sidechain_alignment_angle(
        self, R1, R2, sidechain_atom_1="default", sidechain_atom_2="default"
    ):
        """Per-frame angle between two residues' sidechain orientation vectors.

        For each residue a "sidechain vector" is the CA-to-tip vector, where
        the tip atom is the canonical sidechain terminus (e.g. CB for Ala,
        CZ for Phe/Tyr/Arg). The returned angle is between those two
        vectors: near 0 degrees the two sidechains point in the same
        direction (parallel), near 180 degrees they point in opposite
        directions (antiparallel), and near 90 degrees they are orthogonal.
        Note that the angle alone does not say whether two antiparallel
        sidechains face each other or point away from each other; that
        needs the CA-CA vector as well (e.g. via
        :meth:`get_inter_residue_atomic_distance`). In a random-coil
        ensemble the angle follows a sine distribution with a mean of 90
        degrees.

        Default tip atoms (from the OPLS-AA force field)::

            ALA: CB    CYS: SG    ASP: CG    GLU: CD    PHE: CZ
            HIS: NE2   ILE: CD1   LYS: NZ    LEU: CG    MET: CE
            ASN: CG    PRO: CG    GLN: CD    ARG: CZ    SER: OG
            THR: CB    VAL: CB    TRP: CG    TYR: CZ

        GLY, ACE, NME have no sidechain and raise.

        Parameters
        ----------
        R1 : int
            Resid of the first residue. Must not be GLY/ACE/NME.
        R2 : int
            Resid of the second residue. Must not be GLY/ACE/NME.
        sidechain_atom_1 : str, optional
            Name of the atom in residue R1 to use as the sidechain tip.
            ``'default'`` (default) uses the canonical OPLS-AA atom from the
            table above; any other string is taken as an atom name (e.g.
            ``'CB'``) and must exist in that residue.
        sidechain_atom_2 : str, optional
            Name of the atom in residue R2 to use as the sidechain tip. Same
            convention as ``sidechain_atom_1``.

        Returns
        -------
        np.ndarray
            1D array of length ``n_frames`` with the per-frame alignment
            angle in degrees.

        Raises
        ------
        SSException
            If this is a one-bead-per-residue coarse-grained chain (there are
            no sidechain atoms to build a vector from), if either residue is
            glycine or a cap, if a residue index is out of range, if a
            custom sidechain atom name cannot be found in the residue, or if
            the sidechain atom coincides with the CA in any frame.

        Example
        -------
        >>> theta = protein.get_sidechain_alignment_angle(5, 45)
        >>> theta.mean()
        82.4
        """

        # a single bead per residue has no sidechain vector to speak of
        if self.__cg_onechain:
            raise SSException(
                "get_sidechain_alignment_angle() is not defined for one-bead-per-residue coarse-grained models: there are no sidechain atoms from which to build a CA->sidechain vector."
            )

        # The initial section is responsible for selecting/defining the sidechain atom and catching any
        # bad inputs. It's a litte drawn out but useful for code clarity reasons.
        # note need to do this with the un-corrected residue index values, hence why it comes first
        self.__check_single_residue(R1)
        self.__check_single_residue(R2)

        if sidechain_atom_1 == "default":
            resname_1 = self.get_amino_acid_sequence(numbered=False)[R1]
            resname_1 = sstools.fix_histadine_name(resname_1)

            # In a two-bead model the only sidechain bead is CB, so the
            # sidechain vector is the CA->CB vector for every residue. Glycine
            # carries no CB and therefore has no sidechain vector.
            if self.__swan:
                if resname_1 == "GLY":
                    raise SSException(f"Residue lacks a valid sidechain ({resname_1})")
                sidechain_atom_1 = "CB"
            else:
                try:
                    sidechain_atom_1 = DEFAULT_SIDECHAIN_VECTOR_ATOMS[resname_1]

                    if sidechain_atom_1 == "ERROR":
                        raise SSException(
                            f"Residue lacks a valid sidechain ({resname_1})"
                        )

                except KeyError:
                    raise SSException(
                        f"Cannot parse residue at position {R1} (residue name = {resname_1}) "
                    )
        # otherwise sidechain_atom_1 is taken verbatim as an atom name and is
        # validated against the residue's atoms below

        if sidechain_atom_2 == "default":
            resname_2 = self.get_amino_acid_sequence(numbered=False)[R2]
            resname_2 = sstools.fix_histadine_name(resname_2)

            if self.__swan:
                if resname_2 == "GLY":
                    raise SSException(f"Residue lacks a valid sidechain ({resname_2})")
                sidechain_atom_2 = "CB"
            else:
                try:
                    sidechain_atom_2 = DEFAULT_SIDECHAIN_VECTOR_ATOMS[resname_2]

                    if sidechain_atom_2 == "ERROR":
                        raise SSException(
                            f"Residue lacks a valid sidechain ({resname_2})"
                        )

                except KeyError:
                    raise SSException(
                        f"Cannot parse residue at position {R2} (residue name = {resname_2}) "
                    )
        # otherwise sidechain_atom_2 is taken verbatim as an atom name and is
        # validated against the residue's atoms below

        ### At this point we have atom names defined - check they actually
        ### exist in the residues in question before slicing
        def _select_one(resid, atom_name, label):
            idx = self.topology.select(f'resid {resid} and name "{atom_name}"')
            if len(idx) != 1:
                raise SSException(
                    f'Could not find exactly one atom named "{atom_name}" in residue {resid} ({label}); found {len(idx)}.'
                )
            return idx

        TRJ_1_SC = self.traj.atom_slice(_select_one(R1, sidechain_atom_1, "R1"))
        TRJ_1_CA = self.traj.atom_slice(_select_one(R1, "CA", "R1"))

        TRJ_2_SC = self.traj.atom_slice(_select_one(R2, sidechain_atom_2, "R2"))
        TRJ_2_CA = self.traj.atom_slice(_select_one(R2, "CA", "R2"))

        # compute CA-SC vectors, shape (n_frames, 3). mdtraj stores float32
        # coordinates; the angle is computed in float64 because arccos near
        # +-1 turns float32 rounding into errors of ~0.03 degrees
        R1_vector = (TRJ_1_SC.xyz[:, 0, :] - TRJ_1_CA.xyz[:, 0, :]).astype(np.float64)
        R2_vector = (TRJ_2_SC.xyz[:, 0, :] - TRJ_2_CA.xyz[:, 0, :]).astype(np.float64)

        norm_1 = np.linalg.norm(R1_vector, axis=1)
        norm_2 = np.linalg.norm(R2_vector, axis=1)

        # a tip atom sitting on the CA (e.g. sidechain_atom='CA') gives a
        # zero-length vector whose direction is undefined; previously this
        # came back as NaN with only a numpy RuntimeWarning
        if np.any(norm_1 == 0) or np.any(norm_2 == 0):
            raise SSException(
                "get_sidechain_alignment_angle(): the CA->sidechain vector has zero length in at least one frame (the sidechain atom coincides with the CA), so the angle is undefined."
            )

        # convert to unit vectors, take the per-frame dot product, and do
        # arccos + rad->deg to get the angle. Clip: rounding can push the dot
        # product of (anti)parallel unit vectors a hair past +-1, where arccos
        # is NaN
        V1 = R1_vector / norm_1[:, None]
        V2 = R2_vector / norm_2[:, None]
        dots = np.clip(np.sum(V1 * V2, axis=1), -1.0, 1.0)

        return np.rad2deg(np.arccos(dots))

    # ........................................................................
    #
    #
    def get_dihedral_mutual_information(
        self,
        angle_name="psi",
        bwidth=np.pi / 5.0,
        stride=1,
        weights=False,
        normalize=False,
        etol=0.0000001,
    ):
        """Mutual-information matrix between every pair of a chosen dihedral.

        For each pair of dihedrals :math:`(\\phi_i, \\phi_j)` of the same
        type, this computes the mutual information

        .. math::
            I(\\phi_i; \\phi_j) = H(\\phi_i) + H(\\phi_j) - H(\\phi_i, \\phi_j)

        where the Shannon entropies :math:`H` come from binned histograms.
        The natural baseline for interpretation is the equivalent matrix
        computed on a polymer-model reference ensemble (e.g. an
        excluded-volume simulation), since the absolute values are
        bin-width-dependent. Setting ``normalize=True`` divides each entry
        by the joint entropy, which can help with comparisons across
        ensembles of different sizes.

        Parameters
        ----------
        angle_name : {'phi', 'psi', 'omega', 'chi1'}, optional
            Dihedral to use. Default ``'psi'``. (``chi2``-``chi5`` are not
            supported by this method.)
        bwidth : float, optional
            Histogram bin width on the ``[-pi, pi]`` interval. Smaller
            widths give a finer-grained estimate but need more data.
            Default ``pi/5``.
        stride : int, optional
            Use every ``stride``-th frame. Default 1.
        weights : array_like or False, optional
            Per-frame weights for re-weighted MI estimation, one entry per
            trajectory frame (``len(weights) == n_frames``), validated by
            :func:`soursop.ssutils.validate_weights`; when ``stride > 1`` the
            vector is subsampled with the same stride and renormalised so it
            lines up with the analysed frames. Default ``False``.
        normalize : bool, optional
            If True, divide each MI value by the joint entropy. Default False.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray
            Symmetric ``(n_dihedrals, n_dihedrals)`` mutual-information
            matrix. The diagonal is the self-information of each dihedral.

        Raises
        ------
        SSException
            If ``bwidth`` is not in ``(0, 2*pi]`` or ``angle_name`` is not
            one of the four allowed strings.

        Example
        -------
        >>> MI = protein.get_dihedral_mutual_information(angle_name='psi')
        >>> MI.shape
        (92, 92)
        """

        ## ..................................................
        ## SAFETY FIRST!
        ##
        # two-bead models lack the backbone/sidechain atoms required to
        # define phi/psi/omega/chi dihedrals, so dihedral mutual information is
        # undefined.
        if self.__swan:
            raise SSException(
                "get_dihedral_mutual_information() is not defined for two-bead (CA/CB) coarse-grained models: the underlying phi/psi/omega/chi dihedrals require N/C/O backbone and sidechain heavy atoms that the CA/CB representation does not contain."
            )
        if self.__cg_onechain:
            raise SSException(
                "get_dihedral_mutual_information() is not defined for one-bead-per-residue coarse-grained models: a single bead per residue has no dihedrals (mdtraj returned an empty angle set, which used to come back as a 0 x 0 matrix)."
            )

        # verify binwidth input values
        if bwidth > 2 * np.pi or not (bwidth > 0):
            raise SSException(
                f"The bwidth parameter must be between 2*pi and greater than 0. Received {bwidth}"
            )

        # if stride was passed make sure it's ok
        self.__check_stride(stride)

        # if weights were passed make sure they're LEGIT!
        weights = self.__check_weights(weights, stride, etol)

        # check input keyword selector
        ssutils.validate_keyword_option(
            angle_name, ["chi1", "phi", "psi", "omega"], "angle_name"
        )

        ## ..................................................

        # define histogram bins based on passed bin width
        bins = np.arange(-np.pi, np.pi + bwidth, bwidth)

        # construct the selector dictionary
        selector = {
            "phi": md.compute_phi,
            "omega": md.compute_omega,
            "psi": md.compute_psi,
            "chi1": md.compute_chi1,
        }

        # check the angle_name is an allowed name
        if angle_name not in list(selector.keys()):
            raise SSException(
                f"The variable angle_name was set to {angle_name}, which is not one of phi, omega, psi, chi1"
            )

        # select and compute the relevant angles of the subtrajectory
        fx = selector[angle_name]
        angles = fx(self.traj[0::stride])

        # construct empty matrices
        SIZE = len(angles[0])
        MI_mat = np.zeros((SIZE, SIZE))

        # populate matrices note we only compute the upper right triangle
        # but can populate the lower half because it's a symmetrical matrix
        for i in range(0, SIZE):
            for j in range(i, SIZE):
                X = np.transpose(angles[1])[j]
                Y = np.transpose(angles[1])[i]
                MI = ssmutualinformation.calc_MI(
                    X, Y, bins, weights, normalize, etol=etol
                )

                MI_mat[i, j] = MI
                MI_mat[j, i] = MI

        return MI_mat

    # ........................................................................
    #
    #
    def get_local_to_global_correlation(
        self,
        mode="COM",
        n_cycles=100,
        max_num_pairs=10,
        stride=20,
        weights=False,
        verbose=True,
        etol=0.0000001,
    ):
        """How well finite subsets of inter-residue distances predict global Rg.

        For each ``k`` in ``[1, max_num_pairs)``, this randomly picks ``k``
        distinct inter-residue distance pairs (without replacement)
        ``n_cycles`` times and computes the
        correlation between the chain's :math:`R_g^2` and the mean-squared
        of those ``k`` distances. Averaging the correlations across cycles
        gives a per-``k`` measure of how informative a finite local
        measurement is about the global chain dimensions.

        This is intended to inform experimental design (e.g. how many
        smFRET pairs are "enough" to pin down :math:`R_g`).

        Parameters
        ----------
        mode : {'COM', 'CA'}, optional
            Distance type. Default ``'COM'``.
        n_cycles : int, optional
            Number of random pair-resamples per ``k``. Default 100. Larger
            ``n_cycles`` reduces sampling noise; values below ~50 are not
            recommended.
        max_num_pairs : int, optional
            Upper bound on the number of pairs sampled. Default 10. Beyond
            10-20 the average correlation typically saturates close to 1.
        stride : int, optional
            Use every ``stride``-th frame. Default 20.
        weights : array_like or False, optional
            Per-frame weights for the covariance computation, one entry per
            trajectory frame (``len(weights) == n_frames``), validated by
            :func:`soursop.ssutils.validate_weights` and subsampled with
            ``stride`` (then renormalised). Default ``False`` (uniform
            weighting).
        verbose : bool, optional
            If True (default), print one status line per ``k``.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        tuple of length 4
            ``(raw, n_pairs, mean_corr, std_corr)`` where:

            * ``raw`` (np.ndarray of shape ``(n_cycles * (max_num_pairs - 1), 2)``):
              one row per resample; col 0 is ``k`` and col 1 is the
              :math:`R_g^2` vs. local-mean-square correlation for that
              resample.
            * ``n_pairs`` (np.ndarray): the ``k`` values used,
              ``[1, 2, ..., max_num_pairs - 1]``.
            * ``mean_corr`` (np.ndarray): mean correlation per ``k``.
            * ``std_corr`` (np.ndarray): standard deviation of correlation
              per ``k`` (assumes Gaussian distribution, may be approximate).

        Raises
        ------
        SSException
            If ``mode`` is invalid, if ``stride`` is invalid, if fewer than
            two frames remain after striding (a correlation is undefined for
            a single frame - note the default ``stride=20`` needs at least 21
            frames), if fewer than two strided frames carry non-zero weight,
            if ``n_cycles`` or ``max_num_pairs`` is not a positive integer
            (``max_num_pairs`` must be at least 2), if ``max_num_pairs - 1``
            exceeds the number of distinct residue pairs, if the strided Rg
            length disagrees with the inter-residue distance length, or if
            the installed numpy version cannot accept ``aweights`` in
            ``numpy.cov``.

        Example
        -------
        >>> import numpy as np
        >>> np.random.seed(42)   # the pair-resampling consumes the RNG
        >>> raw, ks, mean_c, std_c = protein.get_local_to_global_correlation()
        """

        # a correlation coefficient needs at least two frames. With the
        # default stride of 20 on a short trajectory the strided ensemble is a
        # single frame and every correlation is NaN; previously that came back
        # silently (with only a numpy RuntimeWarning), so refuse it up front.
        # The shared stride check also rejects non-integer strides, which
        # previously raised a bare TypeError here.
        self.__check_stride(stride)
        n_strided = len(range(0, self.n_frames, stride))
        if n_strided < 2:
            raise SSException(
                f"get_local_to_global_correlation(): stride={stride} leaves "
                f"{n_strided} of {self.n_frames} frames, but a correlation needs "
                "at least two. Reduce stride (the default is 20)."
            )

        weights = self.__check_weights(weights, stride, etol)

        # the same holds for the weighted ensemble: a one-hot (or otherwise
        # single-frame) weight vector leaves every correlation undefined
        if weights is not False and np.count_nonzero(weights) < 2:
            raise SSException(
                "get_local_to_global_correlation(): fewer than two of the "
                "strided frames carry non-zero weight, so the correlation is "
                "undefined."
            )

        ssutils.validate_keyword_option(mode, ["CA", "COM"], "mode")

        for label, value in (("n_cycles", n_cycles), ("max_num_pairs", max_num_pairs)):
            if isinstance(value, bool) or not isinstance(value, numbers.Integral):
                raise SSException(
                    f"get_local_to_global_correlation(): {label} must be an integer; received {value!r}"
                )
        if n_cycles < 1:
            raise SSException(
                f"get_local_to_global_correlation(): n_cycles must be at least 1; received {n_cycles}"
            )
        if max_num_pairs < 2:
            raise SSException(
                f"get_local_to_global_correlation(): max_num_pairs must be at least 2 (k runs from 1 to max_num_pairs - 1); received {max_num_pairs}"
            )

        # define first and last residue that has a CA
        start = self.resid_with_CA[0]
        end = self.resid_with_CA[-1]

        FIRST_CHECK = True

        # Hoist the per-residue CA position out of the O(n^2) pair loop.
        # get_inter_residue_atomic_distance recomputes each residue's CA
        # center-of-mass from scratch on every call; caching it per
        # residue is byte-identical but O(n) rather than O(n^2). The
        # hoist consumes no RNG, so the downstream pair-resampling sees
        # an identical stream and its output is unchanged.
        if mode == "CA":
            _ca = self.__ca_position_cache(stride)

        # start with a sequence separation of 1
        for seq_sep in range(1, self.n_residues):
            ssio.status_message(f"On sequence separation {seq_sep}", verbose)

            # NOTE: +1 so B = pos + seq_sep can reach the terminal CA residue
            # `end`. Without it every pair whose second residue is the
            # C-terminal residue was silently dropped (the terminal residue
            # never entered the local-vs-global correlation), unlike the
            # analogous loop in get_internal_scaling.
            for pos in range(start, end - seq_sep + 1):
                # define the two positions
                A = pos
                B = pos + seq_sep

                # get the distance for every stride-th frame between those two positions using either the CA
                # mode or the COM mode
                if mode == "CA":
                    # byte-identical to get_inter_residue_atomic_distance(A, B, stride=stride)
                    distance = np.linalg.norm(_ca(A) - _ca(B), axis=1)

                elif mode == "COM":
                    distance = self.get_inter_residue_COM_distance(A, B, stride=stride)

                if FIRST_CHECK:
                    all_distances = distance
                    FIRST_CHECK = False
                else:
                    all_distances = np.vstack((all_distances, distance))

        full_rg = self.get_radius_of_gyration()
        stride_rg = full_rg[0::stride]

        if len(stride_rg) != len(all_distances[0]):
            raise SSException(
                "Something when wrong when comparing stride-derived Rg and internal distances, this is a bug in the code...)"
            )

        # total number of distance pairs
        n_pairs = len(all_distances)

        # pairs are drawn without replacement, so k cannot exceed the number
        # of distinct pairs on offer
        if max_num_pairs - 1 > n_pairs:
            raise SSException(
                f"get_local_to_global_correlation(): max_num_pairs={max_num_pairs} asks for up to {max_num_pairs - 1} distinct pairs, but this chain only has {n_pairs}"
            )

        pair_selection_vector = np.arange(1, max_num_pairs, 1)

        return_data = np.zeros((len(pair_selection_vector) * n_cycles, 2))

        # Default (unweighted) behaviour: uniform weights, so the weighted
        # covariance path below reduces to the ordinary Pearson
        # correlation - byte-identical to the previous default. If the
        # caller supplied weights they were validated, strided and
        # renormalised by __check_weights() above and are now used
        # directly (previously they were silently discarded here, so the
        # weighted path was a no-op - that bug is fixed).
        if weights is False:
            weights = np.repeat(1.0 / len(stride_rg), len(stride_rg))

        idx = 0
        for n_selected in pair_selection_vector:
            ssio.status_message(f"On {n_selected} pairs selected", verbose)
            for i in range(0, n_cycles):
                # select n_selected *different* pairs. Prior to 2.0.6 this
                # used np.random.randint, which samples with replacement, so
                # a "k-pair" set could contain the same pair more than once
                idx_selection = np.random.choice(n_pairs, n_selected, replace=False)

                # this next line means that for each idx_selection value (i.e. for each pair of distances)
                # we calculate the squared value of each distance, then for each conformation SUM all the pairs
                # and then for each of those n_frame summs divide by 2 * n_selected squared
                # this gives a series of values for EACH conformation (so local mean is a 1xn_configurations vector)
                local_mean_square = np.sum(
                    np.power(all_distances[idx_selection], 2), 0
                ) / (2 * (n_selected * n_selected))

                # correlation between local mean square and rg_square - returns a SINGLE value

                # THIS is the covariance matrix, but we can pass a weighting factor to this making it better suited for
                # weighted ensembles

                if weights is not False:
                    try:
                        cov_matrix = np.cov(
                            np.vstack((local_mean_square, np.power(stride_rg, 2))),
                            ddof=0,
                            aweights=weights,
                        )
                    except TypeError:
                        # this probaby happend because the version of numpy doesn't support aweights. If this is the case try again
                        # without weights assuming weights are equal
                        if len(set(weights)) == 1:
                            cov_matrix = np.cov(
                                np.vstack((local_mean_square, np.power(stride_rg, 2)))
                            )
                        else:
                            raise SSException(
                                f'Weights being passed to get_global_from_local but the current version of numpy ({np.version.full_version}) may not support weights via the "aweights" keyword...'
                            )

                    # this computes the upper right square from the correlation matrix from the covariance matrix using (Rij = (Cij/(sqrt(Cii - Cjj))) where i and j are
                    # 0 and 1 respectively
                    c = cov_matrix[0, 1] / (
                        np.sqrt(cov_matrix[0, 0] * cov_matrix[1, 1])
                    )
                else:
                    # this is the correlation matrix and was the old way of doing this
                    c = np.corrcoef(local_mean_square, np.power(stride_rg, 2))[0][1]

                return_data[idx] = [n_selected, c]
                idx = idx + 1

        # leaving this here incase we want to re-introduce the 2D histogram information in later versions...
        # np.histogram2d(np.transpose(return_data)[0],np.transpose(return_data)[1], bins=[np.arange(1,n_pairs), np.arange(0,1,0.01)]))

        return (
            return_data,
            pair_selection_vector,
            np.mean(
                np.reshape(
                    np.transpose(return_data)[1], (len(pair_selection_vector), n_cycles)
                ),
                1,
            ),
            np.std(
                np.reshape(
                    np.transpose(return_data)[1], (len(pair_selection_vector), n_cycles)
                ),
                1,
            ),
        )

    # ........................................................................
    #
    #
    def get_end_to_end_vs_rg_correlation(
        self, mode="COM", weights=False, etol=0.0000001
    ):
        """Pearson correlation between per-frame :math:`R_e^2` and :math:`R_g^2`.

        For a Gaussian chain Debye's result gives :math:`R_e^2 = 6 R_g^2`,
        but in practice the correlation is a more useful diagnostic of how
        fractal-like (or otherwise) the chain is. This method returns the
        Pearson correlation across frames between the end-to-end distance
        squared and the radius of gyration squared.

        Parameters
        ----------
        mode : {'COM', 'CA'}, optional
            Type of distance to use for the end-to-end distance.
            Default ``'COM'``.
        weights : array_like or False, optional
            Per-frame re-weighting vector (``len == n_frames``), validated by
            :func:`soursop.ssutils.validate_weights`. ``False`` (default)
            gives the ordinary Pearson correlation; if supplied the
            correlation is computed from the frame-weighted covariance
            (:func:`soursop.ssutils.weighted_corr`).
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        float
            Pearson correlation coefficient in ``[-1, 1]``.

        Raises
        ------
        SSException
            If ``mode`` is invalid, if the weights are invalid, or (with
            weights) if fewer than two frames carry non-zero weight.

        Example
        -------
        >>> protein.get_end_to_end_vs_rg_correlation()
        0.92
        """

        # validate the keyword
        ssutils.validate_keyword_option(mode, ["CA", "COM"], "mode")

        # get end-to-end distance
        distance = self.get_end_to_end_distance(mode)

        # get radius of gyration
        full_rg = self.get_radius_of_gyration()

        # NOTE this is the same as Re^2 =  RG^2/ 6 (standard Debye result for a Gaussian chain) - basically asking
        # about fractality more than a specific chain model, because examining correlation the scalar factor doesn't
        # matter , ie really this is Rg^2 vs Re^2 - scalar is irrelevant. But, this approach is consistent with
        # the approach in the get_local_to_global_correlation() function
        local_mean_square = np.power(distance, 2) / (2)

        weights = self.__check_weights(weights, 1, etol)
        if weights is False:
            c = np.corrcoef(local_mean_square, np.power(full_rg, 2))[0][1]
        else:
            c = ssutils.weighted_corr(local_mean_square, np.power(full_rg, 2), weights)

        return c

    # ........................................................................
    #
    #
    def __swan_secondary_structure(
        self,
        R1_real,
        R2_real,
        helix_window,
        helix_rmsd_thresh,
        beta_window,
        beta_rmsd_thresh,
    ):
        """Assign per-frame secondary structure for a two-bead model from the CA trace.

        two-bead (CA/CB) models lack the N/C/O backbone atoms that DSSP and
        backbone dihedrals require, so secondary structure is assigned purely
        from the CA coordinates by comparison against idealized templates.

        * Helix: a residue is helical in a frame if it falls inside any
          ``helix_window``-length CA fragment whose minimal-RMSD superposition
          onto an idealized alpha-helix (``ssutils.ideal_helix_ca``) is
          below ``helix_rmsd_thresh`` Angstroms.
        * Extended/beta: identically, against an idealized extended strand
          (``ssutils.ideal_extended_ca``) with its own ``beta_window`` /
          ``beta_rmsd_thresh``.
        * Each residue is judged independently (it is helical / extended if it
          participates in any qualifying fragment); there is no contiguous-region
          post-processing. Helix takes precedence over beta; everything else is coil.

        Parameters
        ----------
        R1_real, R2_real : int
            First and last (inclusive) residue indices of the region.
        helix_window, beta_window : int
            Number of consecutive CA beads in the idealized-helix / idealized-beta
            comparison fragments.
        helix_rmsd_thresh, beta_rmsd_thresh : float
            RMSD cutoff (Angstroms) below which a CA fragment is helical / extended.

        Returns
        -------
        numpy.ndarray
            Array of shape ``(n_frames, n_residues)`` of single-character
            'H' / 'E' / 'C' codes, matching the layout of ``mdtraj.compute_dssp``.
        """

        # CA coordinates (Angstroms) for the selected residue range, shape
        # (n_frames, n_res, 3). Every residue (including glycine) has a CA.
        ca_atoms = self.topology.select(f'resid {R1_real} to {R2_real} and name "CA"')
        ca = self.traj.xyz[:, ca_atoms, :] * 10.0
        n_frames = ca.shape[0]
        n_res = ca.shape[1]

        helix = np.zeros((n_frames, n_res), dtype=bool)
        extended = np.zeros((n_frames, n_res), dtype=bool)

        # idealized templates for the comparison windows (None if the window does
        # not fit within the selected region). A window below 3 has no shape
        # to compare, and a float used to be truncated silently
        for label, value in (
            ("helix_window", helix_window),
            ("beta_window", beta_window),
        ):
            if isinstance(value, bool) or not isinstance(value, numbers.Integral):
                raise SSException(f"{label} must be an integer; received {value!r}")
            if value < 3:
                raise SSException(f"{label} must be at least 3; received {value}")
            if value > n_res:
                # previously this silently reported 0% for that class, even
                # for a perfect ideal helix one residue shorter than the window
                SSWarning(
                    f"{label}={value} is longer than the {n_res} CA-bearing residues analysed, so no residue can be assigned to that class; it will be reported as 0%."
                )
        WH = int(helix_window)
        WE = int(beta_window)
        helix_template = (
            ssutils.ideal_helix_ca(WH) if (WH >= 3 and n_res >= WH) else None
        )
        beta_template = (
            ssutils.ideal_extended_ca(WE) if (WE >= 3 and n_res >= WE) else None
        )

        for f in range(n_frames):
            frame = ca[f]

            # helix: slide the idealized-helix fragment along the CA trace
            if helix_template is not None:
                for s in range(n_res - WH + 1):
                    if (
                        ssutils.kabsch_rmsd(frame[s : s + WH], helix_template)
                        < helix_rmsd_thresh
                    ):
                        helix[f, s : s + WH] = True

            # extended/beta: slide the idealized-extended fragment along the trace
            if beta_template is not None:
                for s in range(n_res - WE + 1):
                    if (
                        ssutils.kabsch_rmsd(frame[s : s + WE], beta_template)
                        < beta_rmsd_thresh
                    ):
                        extended[f, s : s + WE] = True

        # helix wins ties over beta
        extended = np.logical_and(extended, np.logical_not(helix))

        dssp = np.full((n_frames, n_res), "C", dtype="<U1")
        dssp[helix] = "H"
        dssp[extended] = "E"
        return dssp

    # ........................................................................
    #
    def get_secondary_structure_DSSP(
        self,
        R1=None,
        R2=None,
        return_per_frame=False,
        weights=False,
        etol=0.0000001,
        helix_window=10,
        helix_rmsd_thresh=0.5,
        beta_window=5,
        beta_rmsd_thresh=0.6,
    ):
        """Per-residue secondary structure (helix / extended / coil) via DSSP.

        Runs ``mdtraj.compute_dssp`` on the whole chain (every CA-bearing
        residue, so hydrogen-bond partners outside the region are seen),
        then selects the chosen residue range and summarises it into
        per-residue fractional occupancies (the default) or per-frame binary
        masks (with ``return_per_frame=True``).

        The three buckets are H (helix), E (extended/beta), C (coil). At
        every residue the three values sum to 1 (default mode).

        **two-bead models:** for a two-bead (CA/CB) protein DSSP cannot be used
        (there is no N/C/O backbone), so secondary structure is assigned from
        the CA trace instead. A residue is helical in a frame if it falls inside
        any ``helix_window``-length CA fragment whose RMSD to an idealized
        alpha-helix is below ``helix_rmsd_thresh`` (Angstroms), and extended
        (beta) if it falls inside any ``beta_window``-length fragment matching an
        idealized extended strand within ``beta_rmsd_thresh`` (Angstroms). The
        ``helix_window`` / ``helix_rmsd_thresh`` / ``beta_window`` /
        ``beta_rmsd_thresh`` arguments are ignored for all-atom and one-bead proteins.

        Parameters
        ----------
        R1 : int, optional
            First residue of the region. ``None`` (default) means the first
            CA-bearing residue. Both endpoints must be CA-bearing residues:
            a cap (ACE/NME) has no backbone for DSSP to classify, and an
            explicit region that includes one raises an ``SSException``.
        R2 : int, optional
            Last residue of the region. ``None`` (default) means the last
            CA-bearing residue.
        return_per_frame : bool, optional
            * False (default): return per-residue fractional occupancies.
            * True: return per-frame binary 1/0 masks.
        weights : array_like or False, optional
            Per-frame re-weighting vector (``len == n_frames``), validated
            by :func:`soursop.ssutils.validate_weights`. Only valid with
            ``return_per_frame=False``: the per-residue fractional
            occupancies become the deterministic frame-weighted fractions.
            Supplying ``weights`` with ``return_per_frame=True`` raises an
            ``SSException`` (a per-frame mask is not an ensemble average).
            Default ``False`` (unweighted).
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.
        helix_window : int, optional
            (two-bead models only) Number of consecutive CA beads in the idealized-helix
            comparison fragment. Must be an integer of at least 3. Default ``10``.
            Ignored for all-atom and one-bead proteins. If the chain has fewer
            CA-bearing residues than the window, no residue can be classed as
            helix and a :class:`~soursop.ssexceptions.SoursopWarning` is emitted.
        helix_rmsd_thresh : float, optional
            (two-bead models only) RMSD cutoff (Angstroms) below which a CA fragment is
            classed helical. Default ``0.5``. Ignored for all-atom and one-bead proteins.
        beta_window : int, optional
            (two-bead models only) Number of consecutive CA beads in the idealized-extended
            comparison fragment. Must be an integer of at least 3. Default ``5``.
            Ignored for all-atom and one-bead proteins. As for ``helix_window``,
            a window longer than the chain means nothing can be classed as
            extended (with a warning). Note that for two-bead models ``E``
            means a locally extended CA zig-zag, not a hydrogen-bonded
            beta-sheet as in DSSP, so it is typically higher than the DSSP
            ``E`` fraction for the same (all-atom) ensemble.
        beta_rmsd_thresh : float, optional
            (two-bead models only) RMSD cutoff (Angstroms) below which a CA fragment is
            classed extended/beta. Default ``0.6``. Ignored for all-atom and one-bead proteins.

        Returns
        -------
        tuple of length 4
            ``(resid_list, helix, extended, coil)`` where:

            * ``resid_list`` (list of int): residue indices covered.
            * If ``return_per_frame=False``: ``helix``, ``extended``, ``coil``
              are 1D arrays of length ``len(resid_list)`` with per-residue
              fractional time in each bucket.
            * If ``return_per_frame=True``: ``helix``, ``extended``, ``coil``
              are 2D arrays of shape ``(n_frames, len(resid_list))`` with
              1 / 0 entries indicating presence of that bucket in that frame.

        Example
        -------
        >>> resids, h, e, c = protein.get_secondary_structure_DSSP()
        >>> h.mean()    # mean helicity across the chain
        0.32
        """

        # one-bead-per-residue chains have no backbone at all, so mdtraj's DSSP
        # returns 'NA' for every residue which we would then silently report as
        # 100% coil. Refuse rather than return meaningless numbers.
        if self.__cg_onechain:
            raise SSException(
                "get_secondary_structure_DSSP() is not defined for one-bead-per-residue coarse-grained models: DSSP requires N/CA/C/O backbone atoms that a single-bead representation does not contain (two-bead CA/CB models are supported via the idealized-geometry detector)."
            )

        # build R1/R2 values
        out = self.__get_first_and_last(R1, R2, withCA=True)
        R1_real = out[0]
        R2_real = out[1]

        # DSSP needs a full N/CA/C/O backbone for every residue it is handed.
        # A cap (ACE/NME) has none, and handing one to mdtraj's DSSP is not
        # merely meaningless (it comes back 'NA') - on cap-inclusive
        # trajectories mdtraj's C implementation reads uninitialised memory
        # and intermittently segfaults the interpreter. The defaults already
        # exclude the caps; an explicit region that includes one is rejected.
        for endpoint, label in ((R1_real, "R1"), (R2_real, "R2")):
            if endpoint not in self.resid_with_CA:
                raise SSException(
                    f"get_secondary_structure_DSSP(): {label}={endpoint} is a "
                    "residue without a CA atom (a cap or non-standard residue), "
                    "which DSSP cannot classify. Restrict the region to CA-bearing "
                    f"residues ({self.resid_with_CA[0]} to {self.resid_with_CA[-1]} "
                    "on this chain), or leave R1/R2 as None."
                )

        # DSSP (and the two-bead CA-trace detector) look at neighbours, so the
        # assignment is made once over the whole CA-bearing chain and the
        # requested residues are then selected. Prior to 2.0.6 the region was
        # sliced out first, which dropped H-bond partners outside it and made
        # a sub-region's assignment differ from the whole-chain one even at
        # interior residues. Default calls are unchanged.
        ca_first, ca_last = self.resid_with_CA[0], self.resid_with_CA[-1]
        ats = self.traj.atom_slice(
            self.topology.select(f"resid {ca_first} to {ca_last}")
        )

        # validate optional per-frame re-weighting (only meaningful for the
        # collapsed per-residue fractions; a per-frame mask is not an
        # ensemble average)
        wv = self.__check_weights(weights, 1, etol)
        if wv is not False and return_per_frame is True:
            raise SSException(
                "get_secondary_structure_DSSP(): weights are only valid "
                "with return_per_frame=False (a per-frame binary mask is "
                "not a re-weighted ensemble average)."
            )

        # compute the per-frame per-residue secondary structure assignment. For
        # two-bead models this comes from the CA-trace idealized-helix / idealized-beta
        # detector; for everything else from mdtraj's DSSP. Both return an
        # (n_frames, n_residues) array of single-character 'H' / 'E' / 'C' codes,
        # so the downstream collapsing logic is identical.
        if self.__swan:
            dssp_full = self.__swan_secondary_structure(
                ca_first,
                ca_last,
                helix_window,
                helix_rmsd_thresh,
                beta_window,
                beta_rmsd_thresh,
            )
        else:
            dssp_full = md.compute_dssp(ats)
            # mdtraj returns 'NA' for residues it cannot treat as protein.
            # If that is every residue the chain has no usable N/CA/C/O
            # backbone (e.g. a two-bead model that was not recognised as
            # one), and folding 'NA' into coil would report 100% coil
            if np.all(dssp_full == "NA"):
                raise SSException(
                    "get_secondary_structure_DSSP(): mdtraj's DSSP could not assign any residue (every residue came back 'NA'), which means the chain has no usable N/CA/C/O backbone. For a two-bead CA/CB model pass swan_trajectory=True to SSTrajectory (or swan=True to SSProtein) so the CA-trace detector is used."
                )
        # column k of dssp_full is residue ca_first + k
        dssp_data = dssp_full[:, (R1_real - ca_first) : (R2_real - ca_first + 1)]
        reslist = list(range(R1_real, R2_real + 1))

        C_vector = []
        E_vector = []
        H_vector = []

        # if we want per-frame
        if return_per_frame is True:
            for f in dssp_data:
                is_H = f == "H"
                is_E = f == "E"
                # Coil = anything that is neither helix nor strand. This folds
                # mdtraj's 'NA' code (emitted where DSSP cannot classify a
                # residue, e.g. chain termini / caps) into coil, so H/E/C form
                # a complete partition. Previously 'NA' matched none of H/E/C,
                # so those residues summed to < 1, contradicting the docstring.
                C_vector.append((~is_H & ~is_E).astype(int).tolist())
                E_vector.append(is_E.astype(int).tolist())
                H_vector.append(is_H.astype(int).tolist())

            return (reslist, np.array(H_vector), np.array(E_vector), np.array(C_vector))

        # note the + 1 because the R1 and R2 positions are INCLUSIVE whereas
        else:
            n_frames = self.n_frames

            dssp_T = dssp_data.transpose()
            for i in range(len(reslist)):
                col = dssp_T[i]
                is_H = col == "H"
                is_E = col == "E"
                # Coil = neither helix nor strand, so mdtraj's 'NA' code (chain
                # termini / caps, where DSSP cannot classify) folds into coil
                # and H/E/C sum to 1 at every residue (see per-frame branch).
                is_C = ~is_H & ~is_E
                if wv is False:
                    C_vector.append(float(np.sum(is_C)) / n_frames)
                    E_vector.append(float(np.sum(is_E)) / n_frames)
                    H_vector.append(float(np.sum(is_H)) / n_frames)
                else:
                    C_vector.append(ssutils.weighted_mean(is_C.astype(float), wv))
                    E_vector.append(ssutils.weighted_mean(is_E.astype(float), wv))
                    H_vector.append(ssutils.weighted_mean(is_H.astype(float), wv))

            return (reslist, np.array(H_vector), np.array(E_vector), np.array(C_vector))

    # ........................................................................
    #
    #
    def get_secondary_structure_BBSEG(
        self, R1=None, R2=None, return_per_frame=False, weights=False, etol=0.0000001
    ):
        """Per-residue secondary structure via the BBSEG2 phi/psi classification.

        Classifies each (phi, psi) pair into one of 9 BBSEG2 bins using a
        lookup table distributed with CAMPARI. Implementation is in pure
        Python, so the result is version-stable across mdtraj releases.

        Only residues for which *both* phi and psi are defined are classified.
        On a capped chain (ACE/NME) that is every real residue; on an uncapped
        chain the terminal residues are excluded, because phi is undefined at
        the N-terminus and psi at the C-terminus. ``resid_list`` always matches
        the classification arrays element-for-element. The dihedrals are
        computed on the whole chain and then restricted to ``[R1, R2]``, so
        an explicit region returns exactly the residues in that range that
        carry both angles (prior to 2.0.6 the topology was sliced first, which
        lost phi at ``R1`` and psi at ``R2``).

        BBSEG2 classes:

        * 0 - unclassified
        * 1 - beta (turn/sheet)
        * 2 - PII (polyproline type II helix)
        * 3 - unusual region
        * 4 - right-handed alpha helix
        * 5 - inverse C7-equatorial (gamma-prime turn)
        * 6 - classic C7-equatorial (gamma turn)
        * 7 - 7-residue-per-turn helix
        * 8 - left-handed alpha helix

        Parameters
        ----------
        R1 : int, optional
            First residue of the region. ``None`` (default) means the first
            residue with phi/psi defined.
        R2 : int, optional
            Last residue of the region. ``None`` (default) means the last
            residue with phi/psi defined.
        return_per_frame : bool, optional
            * False (default): return per-residue fractional occupancies.
            * True: return per-frame binary masks.
        weights : array_like or False, optional
            Per-frame re-weighting vector (``len == n_frames``), validated
            by :func:`soursop.ssutils.validate_weights`. Only valid with
            ``return_per_frame=False``: the per-class per-residue fractional
            occupancies become the deterministic frame-weighted fractions.
            Supplying ``weights`` with ``return_per_frame=True`` raises an
            ``SSException``. Default ``False`` (unweighted).
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        tuple of (list, dict)
            ``(resid_list, per_class)`` where:

            * ``resid_list`` (list of int): residue indices covered - i.e.
              those with both a phi and a psi angle defined.
            * ``per_class`` (dict): keys 0..8 (int), values are either
              1D fractional-occupancy arrays (length ``len(resid_list)``)
              or 2D ``(n_frames, len(resid_list))`` binary masks depending
              on ``return_per_frame``.

        Raises
        ------
        SSException
            If this is a two-bead (CA/CB) coarse-grained model, if no residue
            in the selected region has both phi and psi defined, or if
            ``weights`` is supplied with ``return_per_frame=True``.

        Example
        -------
        >>> resids, classes = protein.get_secondary_structure_BBSEG()
        >>> classes[4].mean()    # mean right-handed-alpha occupancy across chain
        >>> len(resids) == len(classes[4])    # always True
        True

        """

        # two-bead models lack the N/C backbone atoms needed to compute the
        # phi/psi angles that the BBSEG2 classification is built on. Use
        # get_secondary_structure_DSSP() (which has a two-bead-specific CA/CB path)
        # instead.
        if self.__swan:
            raise SSException(
                "get_secondary_structure_BBSEG() is not defined for two-bead (CA/CB) coarse-grained models: it classifies phi/psi angles, which require N/C backbone atoms that the CA/CB representation does not contain. Use get_secondary_structure_DSSP() instead (it has a two-bead-aware CA/CB path)."
            )

        # build R1/R2 values - NOTE that for BBSEG because we compute from PHI/PSI angles
        # we don't need to specify withCA becayse phi/psi are oNLY between valid peptide
        # units, so this means we automatically select the right sets of residues
        (R1_real, R2_real, _) = self.__get_first_and_last(R1, R2, withCA=False)

        # phi/psi are taken from the FULL chain (memoised by get_angles) and
        # only then restricted to the region. phi(i) needs the carbonyl C of
        # residue i-1 and psi(i) the amide N of residue i+1, so slicing the
        # topology down to the region first - as was done prior to 2.0.6 -
        # silently lost phi(R1) and psi(R2) and returned a region two residues
        # short of the one requested. Default (whole-chain) calls are unchanged.
        #
        # The two dihedral sets MUST be aligned by residue rather than paired
        # positionally: on an uncapped chain phi is undefined at the N-terminus
        # and psi at the C-terminus, so phi[k] and psi[k] belong to two
        # different residues. phi dihedrals are [C(i-1), N(i), CA(i), C(i)] and
        # psi dihedrals [N(i), CA(i), C(i), N(i+1)], so in both cases the atom
        # at index 1 belongs to the central residue i.
        phi_atoms, phi_all = self.get_angles("phi")
        psi_atoms, psi_all = self.get_angles("psi")
        phi_for_resid = {quad[1].residue.index: k for k, quad in enumerate(phi_atoms)}
        psi_for_resid = {quad[1].residue.index: k for k, quad in enumerate(psi_atoms)}

        # residues in the region where BOTH dihedrals are defined, ascending
        shared_resids = sorted(
            r
            for r in set(phi_for_resid) & set(psi_for_resid)
            if R1_real <= r <= R2_real
        )

        if len(shared_resids) == 0:
            raise SSException(
                "get_secondary_structure_BBSEG(): no residue in the selected region has "
                "both a phi and a psi angle defined, so no BBSEG classification can be "
                "made. This needs at least three consecutive residues (or two plus a "
                "terminal cap)."
            )

        # get_angles returns (n_dihedrals, n_frames) in degrees; the loop below
        # wants (n_frames, n_residues)
        phi_data = np.asarray(phi_all)[[phi_for_resid[r] for r in shared_resids]].T
        psi_data = np.asarray(psi_all)[[psi_for_resid[r] for r in shared_resids]].T
        reslist = shared_resids

        # extract the relevant information (note shape of phi_data and psi_data will be identical)
        # shape info here is (number_of_frames, number_of_residues) sized
        shape_info = np.shape(phi_data)
        all_classes = []

        # for each frame iterate through and classify each residue, building a shape_info
        # sized matrix where each elements reflects the BBSEG classification of that residue
        # in a given frame
        for f in range(0, shape_info[0]):
            # so each step through the loop we're passing two vectors, each of which
            # is nres residues long
            all_classes.append(self.__phi_psi_bbseg(phi_data[f], psi_data[f]))

        # convert to a numpy array
        all_classes = np.array(all_classes)
        return_bbseg = {}

        # validate optional per-frame re-weighting (only meaningful for the
        # collapsed per-residue fractions)
        wv = self.__check_weights(weights, 1, etol)
        if wv is not False and return_per_frame:
            raise SSException(
                "get_secondary_structure_BBSEG(): weights are only valid "
                "with return_per_frame=False (a per-frame binary mask is "
                "not a re-weighted ensemble average)."
            )

        # if we want per-frame BBSEG secondary structure info
        if return_per_frame:
            # initialize the empty lists to be appended to
            for c in range(0, 9):
                return_bbseg[c] = []

            # cycle over each frame
            for f in all_classes:
                # cycle over each class in each frame to binarize the per-frame/per residue vector
                for c in range(0, 9):
                    return_bbseg[c].append(np.array(f == c, dtype=int).tolist())

            for c in return_bbseg:
                return_bbseg[c] = np.array(return_bbseg[c])
            return (reslist, return_bbseg)
        else:
            # finally cycle through each BBSEG classification type and average
            # over each frame (shape_info[0] is number of frames)

            for c in range(0, 9):
                if wv is False:
                    return_bbseg[c] = np.sum((all_classes == c) * 1, 0) / shape_info[0]
                else:
                    return_bbseg[c] = ssutils.weighted_mean(
                        (all_classes == c).astype(float), wv, axis=0
                    )

            return (reslist, return_bbseg)

    # ........................................................................
    #
    def __phi_psi_bbseg(self, phi_vector, psi_vector):
        """Internal function that takes two equally-matched phi and psi angle
        vectors and based on the pairwise combination classified each pair of
        elements using the BBSEG2 definition. Definition was generated from the
        BBSEG2 file distributed with CAMPARI, and is encoded and stored in the
        _internal_data module.

        NOTE that because this is an internal function we do not double check
        that the phi_vector and psi_vectors are of the same length, but this
        is critical, so if this function is being called make sure this is
        true!

        Parameters
        ----------
        phi_vector :   iterable (list or numpy vector)
             ordered list of phi angles for a specific residue

        psi_vector :   iterable (list or numpy vector)
            ordered list of psu angles for a specific residue

        Returns
        -------

        classes : list
             A list of length equal to phi_vector and psi_vector that
             classifies each pair of phi/psi angles using the BBSEG2
             definition.
        """

        classes = []

        for i in range(len(phi_vector)):
            phi = phi_vector[i]
            psi = psi_vector[i]

            fixed_phi = phi - (phi % 10)
            fixed_psi = psi - (psi % 10)

            # following corrections for edge cases if we hit
            if fixed_phi == 180.0:
                fixed_phi = 170.0

            if fixed_psi == 180.0:
                fixed_psi = 170.0

            # classify the phi/psi values in terms of BBSEG values
            classes.append(BBSEG2[fixed_phi][fixed_psi])

        return classes

    # ........................................................................
    #
    def get_overlap_concentration(self):
        """Overlap concentration :math:`c^*` of the chain, in Molar.

        Defined as the polymer concentration at which independent chains
        begin to occupy the same volume in trans, computed by treating each
        chain as a sphere of radius equal to its mean :math:`R_g`. Useful as
        a coarse limit on dilute-regime behaviour.

        Returns
        -------
        float
            Overlap concentration :math:`c^*` in Molar.

        Example
        -------
        >>> protein.get_overlap_concentration()
        0.0042
        """

        return sspolymer.get_overlap_concentration(
            np.mean(self.get_radius_of_gyration())
        )

    # ........................................................................
    #
    #
    def get_angle_decay(
        self,
        atom1="C",
        atom2="N",
        return_all_pairs=False,
        weights=False,
        etol=0.0000001,
    ):
        """Bond-vector autocorrelation along the chain (persistence-length proxy).

        For each residue we form a single intra-residue vector
        :math:`\\vec{v}_i = \\vec{r}_{atom1} - \\vec{r}_{atom2}`, i.e. pointing
        from ``atom2`` to ``atom1``. With the defaults this is the
        intra-residue N(i) -> C(i) backbone vector (not the peptide bond,
        which joins C(i) to N(i+1)); reversing the direction of every vector
        leaves the correlations unchanged.
        For every pair :math:`(i, j)` we compute
        :math:`\\langle \\hat{v}_i \\cdot \\hat{v}_j \\rangle` across
        frames; averaging over all pairs with the same sequence separation
        :math:`|i-j|` yields the decay profile. A faster initial decay
        implies a less rigid chain.

        Both ``atom1`` and ``atom2`` must exist in every residue, so the
        backbone N/C (or N/CA, CA/C) pair is essentially the only reasonable
        choice.

        Parameters
        ----------
        atom1 : str, optional
            Tip atom name. Default ``'C'``.
        atom2 : str, optional
            Origin atom name. Default ``'N'``.
        return_all_pairs : bool, optional
            If True, additionally return a dict of every individual
            ``"i-j"`` residue-pair correlation, where ``i`` and ``j`` are the
            actual residue ids (resids) of the two residues. Default is
            False.
        weights : array_like or False, optional
            Per-frame re-weighting vector. ``False`` (default) is
            byte-identical to before. If supplied, each residue-pair's
            mean cos(theta) is the deterministic frame-weighted mean
            (the over-pairs averaging per separation is unchanged).
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        np.ndarray OR tuple of (np.ndarray, dict)
            * If ``return_all_pairs=False`` (default): array of shape
              ``(n_separations, 3)`` with columns ``[separation, mean_corr,
              std_corr]``. The first row is ``[0, 1.0, 0.0]`` (self
              correlation).
            * If ``return_all_pairs=True``: ``(array, pair_dict)`` where
              ``pair_dict["i-j"]`` is the mean correlation for the residue
              pair with resids ``i < j`` (self pairs ``"i-i"`` are 1.0).
              Keys use the same 0-based resids as the rest of SOURSOP (so on
              a capped chain the first key is ``"1-1"``); prior to 2.0.6
              they were 1-based positions in ``resid_with_CA``.

        Example
        -------
        >>> decay = protein.get_angle_decay()
        >>> # decay[:, 0] is separation, decay[:, 1] is mean correlation
        """

        # optional deterministic per-frame re-weighting of each pair's
        # mean cos(theta) (weighting is over frames, not over residue
        # pairs - the per-separation mean/std over pairs is unchanged).
        wv = self.__check_weights(weights, 1, etol)

        # first compute all the C-N vector for each residue

        CN_vectors = []
        CN_lengths = []

        for i in self.resid_with_CA:
            # both atoms must exist exactly once in every CA-bearing residue
            # (two-bead CA/CB models have no backbone C or N, and used to fail
            # here with a numpy squeeze error)
            idx1 = self.__residue_atom_lookup(i, atom1)
            idx2 = self.__residue_atom_lookup(i, atom2)
            if len(idx1) != 1 or len(idx2) != 1:
                raise SSException(
                    f"get_angle_decay() needs exactly one atom named '{atom1}' and one "
                    f"named '{atom2}' in every CA-bearing residue, but residue {i} has "
                    f"{len(idx1)} and {len(idx2)} respectively."
                )

            # this extracts the C->N vector for each frame for each residue.
            # xyz is (n_frames, 1, 3); squeeze ONLY the length-1 atom axis
            # (axis=1). A bare np.squeeze() also collapses the frame axis when
            # n_frames == 1, giving a (3,) array that then breaks the axis=1
            # norm below (single-frame trajectories crashed with an AxisError).
            value = np.squeeze(self.traj.atom_slice(idx1).xyz, axis=1) - np.squeeze(
                self.traj.atom_slice(idx2).xyz, axis=1
            )

            # CN_vectors becomes a list where each element is [3 x nframes] array where 3 is the x/y/z
            # vector coordinates.
            CN_vectors.append(value)

            # CN_lengths extracts the ||v|| length of each vector (should be basically the same). We need
            # this for the final linalg operation later
            CN_lengths.append(np.linalg.norm(value, axis=1))

        # calculate the number of residues for which we have C->N vectors
        npos = len(CN_vectors)

        # initialize an empty dictionary - the keys for this are i-j sequence separation,
        # and values are the cos(theta) angle between pairs of vectors
        all_vals = {}
        for i in range(1, npos):
            all_vals[i] = []

        # precompute || u || * || v || wich
        length_multiplier = {}
        for i1 in range(0, npos - 1):
            length_multiplier[i1] = {}
            for j1 in range(i1 + 1, npos):
                length_multiplier[i1][j1] = CN_lengths[i1] * CN_lengths[j1]

        # we then cycle over the non-redudant set of pairwise residues in the protein
        for i1 in range(0, npos - 1):
            for j1 in range(i1 + 1, npos):
                # for each frame calculate (u . v) / (||u|| * ||v||)
                # where u and v are vectors and "." is the dot product between each pair. We're only
                # calculating PAIR-WISE dot product of each [x,y,z] with [x,y,z] vector, so doing
                # np.sum(Matrix*matrix) is SO SO SO much faster than anything else. We also take the
                # average to avoid storing a ton of numbers and generating these giant vectors
                #

                per_frame_cos = (
                    np.sum(CN_vectors[i1] * CN_vectors[j1], axis=1)
                    / length_multiplier[i1][j1]
                )
                if wv is False:
                    all_vals[j1 - i1].append(np.mean(per_frame_cos))
                else:
                    all_vals[j1 - i1].append(ssutils.weighted_mean(per_frame_cos, wv))

        return_matrix = []
        return_matrix.append([0, 1.0, 0.0])
        for k in all_vals:
            return_matrix.append([k, np.mean(all_vals[k]), np.std(all_vals[k])])

        # convert to a matrix at the end
        return_matrix = np.array(return_matrix)

        # if we each possible inter-residue autocorrelation, this generates a dictionary
        # where each unique res1-res2 pair value is represented
        if return_all_pairs:
            # minus 1 because return matrix includes the obligate self correlation which
            # is always 1
            all_pairs_dict = {}

            # keys are built from the actual resids of the CA-bearing residues
            # (CN_vectors[k] belongs to resid_with_CA[k])
            resids = list(self.resid_with_CA)

            # self correlation is always exactly 1
            for r in resids:
                all_pairs_dict[f"{r}-{r}"] = 1.0

            # sep is the |i-j| separation; all_vals[sep] was filled in order
            # of increasing position of the first residue, so the k-th entry
            # is the pair (resids[k], resids[k + sep])
            for sep in all_vals:
                for k, x in enumerate(all_vals[sep]):
                    all_pairs_dict[f"{resids[k]}-{resids[k + sep]}"] = x

            return (return_matrix, all_pairs_dict)
        else:
            return np.array(return_matrix)

    # oxoxoxoxoxooxoxoxoxoxoxoxoxoxoxoxooxoxoxoxoxoxoxoxoxoxoxooxoxoxoxoxoxoxoxoxoxoxooxoxo
    #
    #
    def get_local_collapse(
        self, window_size=10, bins=None, verbose=True, weights=False, etol=0.0000001
    ):
        """Sliding-window local radius of gyration profile.

        At every starting residue ``i`` the local Rg is computed over the
        ``window_size``-residue window ``[i, i + window_size - 1]`` (inclusive),
        producing a per-position profile of
        compaction along the chain. Useful for identifying locally collapsed
        regions in otherwise extended IDPs (and vice versa).

        Parameters
        ----------
        window_size : int, optional
            Size of the sliding window in residues. Must be ``<= n_residues``.
            Default 10.
        bins : np.ndarray or list, optional
            Histogram bin edges in Angstroms (evenly spaced). If None
            (default), ``np.arange(0, 100, 0.1)`` is used, i.e. 0.1 Angstrom
            bins spanning 0-100 Angstroms. Local Rg values outside the bin
            range are silently dropped from the histogram (but not from the
            mean/std), so widen the range if you are using very large windows.
            Prior to 2.0.6 the default was ``np.arange(0, 10, 0.01)``, a
            hangover from when Rg was returned in nanometres, which dropped
            every frame with a local Rg of 10 Angstroms or more.
        verbose : bool, optional
            If True (default), print one status line per starting residue.
        weights : array_like or False, optional
            Per-frame re-weighting vector. ``False`` (default) is
            byte-identical to before. If supplied, each window's mean/std
            is the deterministic weighted mean / weighted (population) std
            and the histogram is frame-weighted and expressed in effective
            frame counts (``n_frames * sum(w)`` per bin), so uniform weights
            reproduce the unweighted counts.
        etol : float, optional
            Tolerance on ``|sum(weights) - 1|``. Default ``1e-7``.

        Returns
        -------
        tuple of (list, list, list, np.ndarray)
            ``(mean, std, histo, bins)`` where:

            * ``mean`` (list of float, length ``n_residues - window_size + 1``):
              mean local Rg per starting residue.
            * ``std`` (same length): standard deviation of local Rg per
              starting residue.
            * ``histo`` (list of np.ndarray, same length): histogram counts
              (effective frame counts when weighted).
            * ``bins`` (np.ndarray): the bin edges actually used.

        Raises
        ------
        SSException
            If ``window_size`` is not an integer in ``[1, n_residues]``, or
            if ``bins`` is malformed (fewer than two edges, not strictly
            increasing, or unevenly spaced).

        Example
        -------
        >>> mean, std, hist, bins = protein.get_local_collapse(window_size=8)
        >>> # plot mean vs residue index to see where the chain collapses
        """
        # validate bins (Angstroms - the local Rg is returned in Angstroms)
        if bins is None:
            bins = np.arange(0, 100, 0.1)
        else:
            try:
                if len(bins) < 2:
                    raise SSException(
                        "Bins should be a numpy defined vector of values - e.g. np.arange(0,1,0.01)"
                    )
            except TypeError:
                raise SSException(
                    "Bins should be a list, vector, or numpy array of evenly spaced values"
                )

            try:
                bins = np.array(bins, dtype=float)
            except ValueError:
                raise SSException(
                    "Passed bins could not be converted to a numpy array of floats"
                )

            # Check the bins are increasing and evenly spaced. Prior to 2.0.6
            # this summed the deviations from the first spacing, so uneven
            # bins whose deviations cancelled (e.g. spacings 1, 2, 0) passed
            diff = np.diff(bins)
            if bins.ndim != 1 or not np.all(diff > 0):
                raise SSException(
                    "Bins must be a 1D vector of strictly increasing bin edges"
                )
            if not np.allclose(diff, diff[0], rtol=1e-6, atol=0):
                raise SSException("The spacing between bins is uneven")

        n_residues = self.n_residues

        # check the window is an appropriate size
        if isinstance(window_size, bool) or not isinstance(
            window_size, numbers.Integral
        ):
            raise SSException(
                f"window_size must be an integer; received {window_size!r}"
            )
        if window_size < 1:
            raise SSException(f"window_size must be at least 1; received {window_size}")
        if window_size > n_residues:
            raise SSException("window_size is larger than the number of residues")

        # optional deterministic frame re-weighting (collapses the
        # per-window frame distribution)
        wv = self.__check_weights(weights, 1, etol)

        meanData = []
        stdData = []
        histo = []

        for i in range(window_size - 1, n_residues):
            ssio.status_message(f"On range {i}", verbose)

            # local radius of gyration in Angstroms
            tmp = self.get_radius_of_gyration(i - (window_size - 1), i)

            if wv is False:
                (b, c) = np.histogram(tmp, bins)
                histo.append(b)
                meanData.append(np.mean(tmp))
                stdData.append(np.std(tmp))
            else:
                # scale the weighted histogram by the number of frames so it
                # is in effective frame counts, like the unweighted one
                # (uniform weights now reproduce the unweighted counts; prior
                # to 2.0.6 a weighted histogram summed to 1 instead)
                (b, c) = np.histogram(tmp, bins, weights=wv)
                histo.append(b * len(wv))
                meanData.append(ssutils.weighted_mean(tmp, wv))
                stdData.append(ssutils.weighted_std(tmp, wv))

        return (meanData, stdData, histo, bins)
