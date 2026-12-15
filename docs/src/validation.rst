.. _validation:

Validation
==========

**In short:** on every data set tested, gPlace's output was identical to pplacer's: 127,343
genomes on the 8 GTDB R226 class-level trees, the full R226 bacterial tree, every other model
pplacer supports and pplacer's options. This page gives the details.

.. note::

   The checks below cover the data sets listed on this page. If gPlace's output ever differs from
   pplacer's on your data, please report it on the
   `issue tracker <https://github.com/cmc-aau/gPlace/issues>`_.

gPlace was validated on 127,343 GlobDB r226 bacterial genomes, each placed on one of the 8 GTDB
R226 bacterial class-level reference trees, by comparing gPlace's jplace files with those written
by pplacer v1.1.alpha19 (``pplacer -m WAG -c <refpkg>``).

.. list-table::
   :widths: 10 12 12 14 14 14 12 12
   :header-rows: 1

   * - Tree
     - Genomes
     - Nodes
     - Best edge identical
     - Placement list identical
     - All printed values identical
     - gPlace time
     - Earlier exact build
   * - 1
     - 14,567
     - 40,100
     - 100%
     - 100%
     - 100%
     - 3 min 30 s
     - 12 min 54 s
   * - 2
     - 22,061
     - 43,130
     - 100%
     - 100%
     - 100%
     - 5 min 41 s
     - 18 min 49 s
   * - 3
     - 12,020
     - 33,840
     - 100%
     - 100%
     - 100%
     - 2 min 37 s
     - 10 min 41 s
   * - 4
     - 16,809
     - 34,020
     - 100%
     - 100%
     - 100%
     - 3 min 24 s
     - 12 min 54 s
   * - 5
     - 11,424
     - 34,722
     - 100%
     - 100%
     - 100%
     - 2 min 35 s
     - 10 min 05 s
   * - 6
     - 25,016
     - 39,238
     - 100%
     - 100%
     - 100%
     - 5 min 19 s
     - 19 min 39 s
   * - 7
     - 20,018
     - 37,070
     - 100%
     - 100%
     - 100%
     - 4 min 17 s
     - 17 min 15 s
   * - 8
     - 5,428
     - 13,714
     - 100%
     - 100%
     - 100%
     - 57 s
     - 3 min 52 s
   * - **All**
     - **127,343**
     -
     - **127,343**
     - **127,343**
     - **127,343**
     - **28 min 25 s**
     - 1 h 46 min

* *All printed values identical*: every number of every placement (edge, likelihood,
  like-weight ratio, distal and pendant lengths) is textually identical to pplacer's file, and the
  112 reference tree strings are byte-identical.
* One run of ``gplace place_batch`` over the 112 query alignment files, 40 worker processes, on
  a 64-vCPU AMD EPYC server, under a hard 64 GB memory limit (``systemd-run MemoryMax=64G``,
  swap disabled). Peak memory: 43.8 GiB = 47.0 GB (tree 2, whole process group). pplacer itself needs ~104 GB to cache tree 2.
* *Earlier exact build*: the first bit-exact version (scalar C kernels, 64 threads), before the
  SIMD kernels, the process pool and the memory-lean three-taxon kernel.

Tiled placement
---------------

Tiled runs (``--tile_edges`` / ``--max_memory``) on the same machine, 40 worker processes, each
under a hard 64 GB limit. Peak memory is the whole process group (cgroup peak).

.. list-table::
   :widths: 16 10 18 22 14 12 12
   :header-rows: 1

   * - Tree
     - Genomes
     - Option (tiles)
     - Compared with
     - Result
     - Peak memory (estimate)
     - Time (untiled)
   * - class-level 8
     - 5,428
     - ``--tile_edges 3000`` (5 tiles)
     - pplacer jplace files
     - all printed values identical
     - 4.0 GiB (5.1)
     - 2 min 47 s (1 min 48 s)
   * - class-level 2
     - 22,061
     - ``--max_memory 12G`` (6 tiles)
     - pplacer jplace files
     - all printed values identical
     - 10.0 GiB (11.1)
     - 11 min 51 s (5 min 41 s)
   * - full bacterial
     - 10,000
     - ``--max_memory 64G`` (5 tiles)
     - pplacer jplace file
     - all printed values identical
     - 55.7 GiB\* (59.0)
     - 22 min 55 s (needs ~245 GiB)
   * - full bacterial
     - 4,040
     - ``--max_memory 60G`` (5 tiles)
     - classification tree of a full-tree pplacer run
     - same edge, pendant and distal lengths
     - 54.3 GiB (56.1)
     - 19 min 35 s (needs ~232 GiB)
   * - full bacterial
     - 127,343
     - ``--max_memory 64G`` (6 tiles)
     - classification tree of a full-tree pplacer run (3,459 genomes in common)
     - same edge, pendant and distal lengths
     - 59.2 GiB (60.3)
     - 2 h 19 min (needs ~490 GiB)

* Full R226 bacterial tree (273,290 nodes), 10,000 random GlobDB genomes: the reference is
  pplacer v1.1.alpha19 run on a 1 TB server (``-j 64 --mmap-file``: 17 h 13 min, 654.9 GiB). Every
  printed value is identical, as is the tree string. \*Largest process, under a hard 64 GiB limit;
  on the 1 TB server gPlace took 13 min 47 s.
* The two other full-tree runs are compared with the classification tree written for a full-tree
  pplacer run of 4,040 genomes, in which each genome is grafted at its best placement. It records the edge and the pendant and distal lengths with 6
  significant digits, but not likelihoods or secondary placements. Every genome in it is on the
  same edge, with the same pendant length as printed and distal lengths within the printing
  precision (largest differences 4.6e-6 and 8.4e-7).
* The 127,343-genome run placed the 112 class-level alignment files on the full tree in
  one ``place_batch``. Its jplace files are also identical, in every printed value, to those of
  the independent tiling prototype that preceded this implementation (24 tiles of up to 13,889
  edges, 19.9 GiB peak, 2 h 38 min).
* *Time (untiled)*: the untiled run of the same job, where it fits in memory (tree 8 rerun
  alone; tree 2 from the table above).

Other models
------------

Every model pplacer v1.1.alpha19 supports (:ref:`models`) was compared with the stock pplacer
binary on the same inputs, untiled and tiled (``gplace place``; every placement record and the tree
string textually identical, including pplacer's ``-inf``/``-nan`` values):

.. list-table::
   :header-rows: 1

   * - Model
     - Reference package
     - Genomes
     - Result (untiled and tiled)
   * - LG, JTT; WAG/LG/JTT + empirical frequencies; WAG, LG, JTT + gamma (alpha 0.05-1.3, 4 and 8 rates)
     - bundled test package (``gplace test --models``)
     - 20 each
     - identical
   * - GTR, WAG, JTT + gamma (PhyML)
     - pplacer's own test data
     - 60 each
     - identical
   * - GTR + CAT (FastTree + taxit), GTR + gamma (raxml-ng)
     - simulated 16S-like DNA, 1,200 and 5,000 references
     - 300 / 1,000
     - identical
   * - WAG + CAT, LG, JTT, WAG + empirical, LG + empirical
     - GTDB R226 class-level package 8
     - 343 each
     - identical
   * - WAG + gamma (alpha 0.8)
     - GTDB R226 class-level package 8
     - 343
     - identical (342 genomes -inf in both, see :ref:`models/gamma_underflow`)

The gamma rates use GSL's gamma functions, which call ``exp``, ``log``, ``pow`` and ``sin``. Their
values in pplacer's v1.1.alpha19 binary (glibc 2.19) were compared under gdb with CORE-MATH's
correctly-rounded functions on 8,088 inputs (the arguments GSL passes for discrete-gamma rates,
plus random ones): identical in every case, while the system glibc 2.39 differed in 7. gPlace binds
GSL's calls to CORE-MATH, and ``gplace check_install`` checks these values.

.. _validation/options:

pplacer's options and inputs
----------------------------

Each of pplacer's settings and input modes that gPlace accepts was compared with the stock pplacer
binary run with the same command line (``gplace place``, untiled and tiled; every placement record
and the tree string textually identical):

.. list-table::
   :header-rows: 1

   * - What
     - Cases
     - Result
   * - ``--ml-tolerance``, ``--start-pend``, ``--max-pend``, ``--max-strikes`` (0, 1, 20),
       ``--strike-box``, ``--max-pitches`` (0, 3, 200), ``--keep-at-most`` (0, 1, 50),
       ``--keep-factor`` (0 to 2), combinations, ``--no-pre-mask`` (also with duplicate and
       non-overlapping queries)
     - 106, on WAG + CAT (protein), GTR + CAT (DNA), WAG + gamma and GTR + gamma packages
     - identical, including the queries pplacer omits (nothing kept) and its errors
   * - Stockholm and gzipped query files; a package with ``aln_sto``; reference order with
       empirical frequencies and ambiguity codes (FASTA and Stockholm orders give different
       placements in pplacer, and in gPlace)
     - 14
     - identical
   * - ``-t``/``-r``/``-s``/``-d`` with PhyML 3.0 stats, RAxML 7 info files (both formats), JSON
       models, ``--model-freqs``, ``--gamma-cats``/``--gamma-alpha``, ``-m``; a package without
       ``phylo_model``; ``-t``/``-r``/``-s`` replacing a package's files; files pplacer cannot read
     - 31
     - identical (failures fail in both)
   * - Model refinement: reference sequences in the query file (FASTA, Stockholm), ``--always-refine``
       (CAT and gamma, with other settings)
     - 11
     - identical
   * - ``-p`` (posterior probabilities): WAG, LG, JTT, empirical frequencies and gamma (4 to 32
       rates) on the bundled test package; pplacer's own test data (GTR + CAT, GTR and WAG + gamma);
       ``--unif-prior``, ``--inform-prior``, ``--prior-lower``, ``--pp-rel-err``, ``--max-pend``,
       ``-p`` before and after other search options; edges of length (almost) 0
     - 32
     - identical (``--pp-rel-err 1e-15`` fails in both)
   * - ``-p`` with the default, uniform and informative (``--prior-lower 0.1``) priors on GTDB
       R226 class-level package 8
     - 343 genomes each
     - identical, including the placements whose integration does not converge (pplacer then uses
       the placement's likelihood)

The unit tests (``tests/test_options.py``, ``tests/test_posterior.py``) repeat a subset against
stored pplacer output.

How exactness was established
-----------------------------

Where results differed during development, pplacer's v1.1.alpha19 release binary (statically
linked, with debug symbols) was traced under gdb and compared with gPlace evaluation by evaluation. This
found the two library differences (GSL 1.16 and glibc 2.19's ``hypot``) and the NaN-retry
behaviour described in :ref:`advanced/engine`. ``gplace check_install`` and ``gplace test`` repeat
the key comparisons on every installation.
