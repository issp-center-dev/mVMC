.. include:: ../../bib/ref.txt

.. _electronphonon:

Electron-phonon coupling (Holstein and SSH types)
=================================================

Expert mode supports linear couplings of lattice displacements to the electron
density (Holstein type), hopping (SSH type), or both. The lattice consists of reference
harmonic oscillators with optional quadratic and quartic corrections.
The variational wave function is the product of the
pair wave function of the electrons, a wave function for each oscillator, and a
correlation factor between the electrons and the displacements
:ref:`[Ohgoe-Imada 2014] <electronphonon_ref>`.

The feature is switched on by the keyword ``PhononOmega`` in the file that
lists the input files (namelist.def). Without it the calculation is the same as
before and the results do not change. The standard mode does not support this
feature.

Model and units
---------------

.. math::

   H = H_{\rm el}
     + \sum_{k} \frac{\omega_k}{2}\left(-\frac{\partial^2}{\partial q_k^2} + q_k^2 - 1\right)
     + \sum_{r,i} g_{ri}\, x_r\, n_i - \sum_{r} s_r\, x_r + \Delta V + H_{\rm SSH} ,
   \qquad x_r = \sum_{k} T_{kr}\, q_k

-  :math:`H_{\rm SSH}` is the hopping modulation given by ``OffDiagEPCoupling``.
   It defaults to zero.

-  :math:`\Delta V=\sum_r (\delta a_r x_r^2 + b_r x_r^4)` is the potential
   correction specified by ``PhononAnharmonic``. It defaults to zero.

-  :math:`H_{\rm el}` is the Hamiltonian of the electrons. The terms that can be
   used are ``Trans`` (real and spin conserving), ``CoulombIntra``,
   ``CoulombInter`` and ``Hund``.

-  :math:`q_k` is the dimensionless coordinate of normal mode :math:`k`. For an
   oscillator with mass :math:`M`, frequency :math:`\omega` and physical
   coordinate :math:`Q`, :math:`q = \sqrt{M\omega}\,Q`. In terms of creation and
   annihilation operators, :math:`q = (b + b^{\dagger})/\sqrt{2}`. The oscillator
   term, including the factor :math:`\omega_k/2`, equals
   :math:`\omega_k b_k^{\dagger} b_k`. **The reported energy excludes the
   zero-point energy of the oscillators.** Add
   :math:`\sum_k \omega_k/2` to compare with values that include it.

-  :math:`x_r` is the displacement that enters the coupling and the measured
   quantities. It is made from :math:`q_k` with the matrix :math:`T_{kr}` given
   in ``PhononFT``. With the unit matrix, :math:`x_r = q_r`. The number of
   displacements equals the number of normal modes.

-  :math:`n_i = n_{i\uparrow} + n_{i\downarrow}` is the number of electrons on
   site :math:`i`.

-  The program uses :math:`T_{kr}`, :math:`g_{ri}` and :math:`s_r` as they are
   given; conversions of units have to be done when the input is prepared. Two
   forms that are common in the literature correspond to the input as follows.

   .. list-table::
      :widths: 50 15 35
      :header-rows: 1

      * - Form in the literature
        - :math:`T`
        - Input value
      * - :math:`-g_{\rm p}\sum_i (b_i^{\dagger}+b_i)\,n_i + \omega\sum_i b_i^{\dagger}b_i`
        - unit matrix
        - :math:`g_{ii} = -\sqrt{2}\,g_{\rm p}`
      * - :math:`g\sum_i X_i n_i + \sum_i \left(P_i^2/2M + M\Omega^2 X_i^2/2\right)`
        - unit matrix
        - :math:`g_{ii} = g/\sqrt{M\Omega}`

Wave function
-------------

.. math::

   \Psi(x_{\rm el}, q) = \Psi_{\rm el}(x_{\rm el})
     \prod_{k} \phi_k(q_k)\,
     \exp\left[\sum_{i,r} \alpha_{ir}\, n_i\, x_r + \sum_{r} \beta_r\, x_r\right],
   \qquad
   \phi_k(q) = e^{-q^2/2} \sum_{n=0}^{N_k} c_{kn}\, \tilde{H}_n(q)

Here :math:`\Psi_{\rm el}` is the electron wave function as before (real pair
wave function, Gutzwiller and Jastrow factors, quantum-number projections) and
:math:`\tilde{H}_n = H_n/\sqrt{2^n n!}` are the normalized Hermite polynomials.
The variational parameters are :math:`c_{kn}` (``PhononCoeff``),
:math:`\alpha_{ir}` (``ElePhProj``) and :math:`\beta_r` (``ElePhProjAux``). All
of them are real. In the list of variational parameters they follow the
electron parameters in this order.

-  Every normal mode has the coefficients of :math:`n=0` and :math:`n=1`. For a
   Gaussian without coupling, use the highest order 1 and keep
   :math:`c_{k1}=0` fixed.

-  The overall scale of :math:`c_{kn}` does not change the wave function. It is
   simplest to fix :math:`c_{k0}` to 1 and to optimize the others.

-  Because the number of electrons is fixed, a uniform change of
   :math:`\alpha_{ir}` over all sites can be compensated by :math:`\beta_r`.
   Both can be optimized together, but the result is easier to read when one of
   them is fixed.

-  The quantum-number projections (``NSPGaussLeg``, ``NMPTrans``) act on the pair
   wave function of the electrons. The oscillator coordinates are not
   transformed.

Input files
-----------

In ``namelist.def``, give each keyword followed by the name of its input
file, one pair per line. Electron-phonon calculations require all three
files under "Basic settings". Add the other files as needed.

Each input file starts with five header lines. Write ``label count`` on
the second line, with any string as the label. All indices start at 0.
Use exactly the listed columns. Extra rows or columns and nonnumeric values
in the data rows cause an input error. An optimization flag of 1 selects a
parameter for optimization and 0 keeps it fixed.

.. list-table:: Basic settings (required)
   :widths: 24 17 24 35
   :header-rows: 1

   * - Keyword
     - Count
     - Data rows
     - Description
   * - PhononOmega
     - number of normal modes
     - ``k`` ``omega``
     - Positive frequency :math:`\omega_k`.
   * - PhononFT
     - square of the number of normal modes
     - ``k`` ``r`` ``T``
     - Transformation matrix :math:`T_{kr}`. List every pair once.
   * - PhononCoeff
     - total number of coefficients
     - ``k`` ``n`` ``idx``, then ``idx`` ``flag``
     - Index of :math:`c_{kn}` and optimization flag. Number the coefficients in increasing order of :math:`k` and, for each :math:`k`, of :math:`n` starting at 0.

.. list-table:: Additional Hamiltonian terms (optional)
   :widths: 24 17 24 35
   :header-rows: 1

   * - Keyword
     - Count
     - Data rows
     - Description
   * - EPCoupling
     - number of rows
     - ``r`` ``i`` ``g``
     - Density–displacement coupling :math:`g_{ri}`. List each pair at most once. Omitted pairs have zero coupling.
   * - OffDiagEPCoupling
     - number of rows
     - ``i`` ``j`` ``spin`` ``r`` ``h``
     - Displacement-dependent hopping. Each row covers both directions.
   * - PhononShift
     - number of normal modes
     - ``r`` ``s``
     - Parameter :math:`s_r` in the linear term :math:`-s_r x_r`. Defaults to zero.
   * - PhononAnharmonic
     - number of rows
     - ``r`` ``delta_a`` ``b``
     - Quadratic and quartic corrections, one row per selected displacement :math:`x_r`.

.. list-table:: Correlation factors in the wave function (optional)
   :widths: 24 17 24 35
   :header-rows: 1

   * - Keyword
     - Count
     - Data rows
     - Description
   * - ElePhProj
     - number of :math:`\alpha`
     - ``i`` ``r`` ``idx``, then ``idx`` ``flag``
     - Index of :math:`\alpha_{ir}` and optimization flag. List every pair once. Several pairs may share an index. Omit the file to leave out :math:`\alpha`.
   * - ElePhProjAux
     - number of :math:`\beta`
     - ``r`` ``idx``, then ``idx`` ``flag``
     - Index of :math:`\beta_r` and optimization flag. Without the keyword :math:`\beta` is not used.

.. list-table:: Initial values of variational parameters (optional)
   :widths: 24 17 24 35
   :header-rows: 1

   * - Keyword
     - Count
     - Data rows
     - Description
   * - InPhononCoeff
     - as PhononCoeff
     - ``idx`` ``real`` ``imaginary``
     - Initial values of :math:`c_{kn}` (see "Initial values and restart").
   * - InElePhProj
     - number of :math:`\alpha` plus number of :math:`\beta`
     - ``idx`` ``real`` ``imaginary``
     - Initial values of :math:`\alpha` followed by :math:`\beta`.

.. list-table:: Measurements (optional)
   :widths: 24 17 24 35
   :header-rows: 1

   * - Keyword
     - Count
     - Data rows
     - Description
   * - XiNj
     - number of pairs
     - ``output index`` ``r`` ``i``
     - Correlation :math:`\langle x_r n_i \rangle` between a displacement and the electron number at a site.
   * - XiXj
     - number of pairs
     - ``output index`` ``r`` ``r'``
     - Correlation :math:`\langle x_r x_{r'} \rangle` between displacements.
   * - PhononHistogram
     - number of rows
     - ``r`` ``Nbin`` ``Xmin`` ``Xmax``
     - Distribution of displacement :math:`x_r`, one row per requested displacement.

With ``NVMCCalMode = 1``, mVMC outputs the mean :math:`\langle x_r\rangle`
for every displacement even if you omit the measurement files.
For :math:`m` pairs in either ``XiNj`` or ``XiXj``, use each output index
from 0 to :math:`m-1` once per file. Results appear in output index order
in ``xxx_xinj_yyy.dat`` and ``xxx_xixj_yyy.dat``, respectively.

**XiNj input example**

To measure :math:`\langle x_0 n_1\rangle` for displacement 0 and the
electron number at site 1, add ``XiNj xinj.def`` to ``namelist.def``
and specify the pair in the input file ``xinj.def`` as follows.

.. code-block:: text

    ======================
    NXiNj 1
    ======================
    ======================
    ======================
    0 0 1

The row ``0 0 1`` specifies output index 0, displacement 0 and site 1.
The three columns of ``xxx_xinj_yyy.dat`` give displacement index 0,
site index 1 and :math:`\langle x_0 n_1\rangle`.

**Two-site input example**

This example uses two normal modes (highest order 1) and two parameters
for :math:`\alpha`, one for the same site (index 0) and one for the
neighbouring site (index 1).

Lines added to namelist.def

::

    PhononOmega  phononomega.def
    PhononFT     phononft.def
    PhononCoeff  phononcoeff.def
    EPCoupling   epcoupling.def
    ElePhProj    elephproj.def

phononomega.def

::

    ======================
    NPhononMode 2
    ======================
    ========k_omega=======
    ======================
    0 1.0
    1 1.0

phononft.def

::

    ======================
    NPhononFT 4
    ======================
    ========k_r_T=========
    ======================
    0 0 1.0
    0 1 0.0
    1 0 0.0
    1 1 1.0

phononcoeff.def

::

    ======================
    NPhononCoeff 4
    ======================
    ========k_n_idx=======
    ======================
    0 0 0
    0 1 1
    1 0 2
    1 1 3
    0 0
    1 1
    2 0
    3 1

epcoupling.def

::

    ======================
    NEPCoupling 2
    ======================
    ========r_i_g=========
    ======================
    0 0 -0.7071067811865476
    1 1 -0.7071067811865476

elephproj.def

::

    ======================
    NElePhProj 2
    ======================
    ========i_r_idx=======
    ======================
    0 0 0
    0 1 1
    1 0 1
    1 1 0
    0 1
    1 1

**Displacement-dependent hopping (SSH type)**

Add ``OffDiagEPCoupling bond.def`` to ``namelist.def`` to include the following
term. The coefficient :math:`h` has units of energy per unit displacement.

.. math::

   H_{\rm SSH}=\sum_{i<j,\sigma,r} h_{ij\sigma r} x_r B_{ij\sigma},
   \qquad B_{ij\sigma}=c^\dagger_{i\sigma}c_{j\sigma}
                        +c^\dagger_{j\sigma}c_{i\sigma}.

The following ``bond.def`` couples bond (0, 1) to :math:`0.2(x_1-x_0)` for both spins.

.. code-block:: text

    ======================
    NOffDiagEPCoupling 4
    ======================
    ======================
    ======================
    0 1 0 0 -0.2
    0 1 0 1  0.2
    0 1 1 0 -0.2
    0 1 1 1  0.2

-  Site and displacement indices start at zero. Use :math:`i<j` and spin 0
   for up or 1 for down. Coefficients are real and hopping conserves spin.
   Give at least one row and each ``i j spin r`` at most once.
   Contributions from different displacements add.
-  The ``Trans`` term is :math:`-tB`, so for a given bond and spin
   :math:`t_{\rm eff}=t-\sum_r h_r x_r`. A corresponding ``Trans`` entry
   is optional. When converting an older list with equal coefficients for
   both directions, keep only the :math:`i<j` row with its original coefficient.
   Check the model before converting a single direction or unequal coefficients.
-  **Local energy of the sample.** In ``samples/ElectronPhonon/SSH``,
   :math:`t=1` and two electrons occupy the bonding orbital. Each
   :math:`B_{01\sigma}` has eigenvalue 1, giving a static hopping energy
   of :math:`-2`. With the transformation in ``phononft.def``, the
   modulation summed over both spins is
   :math:`0.4(x_1-x_0)=-0.2q_0+0.8q_1`.

   Completing the square shows that a linear term :math:`f_k q_k` shifts
   the centre of an oscillator of frequency :math:`\omega_k` to
   :math:`-f_k/\omega_k` and lowers its energy by :math:`f_k^2/(2\omega_k)`.
   Here the frequencies are 1 and 2. The parameters in ``initial.def`` give
   the Gaussian ground state with the shifted centres :math:`(0.2,-0.4)`.
   The local energy excluding zero points is therefore the same for every sample.

   .. math::

      E_{\rm loc}=-2-\frac{(-0.2)^2}{2\cdot 1}-\frac{0.8^2}{2\cdot 2}
                 =-2-0.02-0.16=-2.18 .

-  **Trial state limitation.** Consider two sites and one displacement
   invariant under site exchange, with nonzero amplitudes for all electron
   configurations. Exchange symmetry requires equal density correlation
   coefficients on the two sites. At fixed particle number the trial state
   then factorizes. For :math:`B=\sum_\sigma B_{01\sigma}` this implies
   :math:`\langle xB\rangle-\langle x\rangle\langle B\rangle=0`.
   Site-dependent correlations can give a nonzero covariance when symmetry
   permits them. Check that the trial state can express the desired correlation
   while preserving the required symmetries.

**Measuring the displacement–bond correlation**

mVMC does not output :math:`\langle x_r B_{ij\sigma}\rangle` directly.
For a fixed wave function, changing :math:`h` leaves the sampling unchanged.
Use two measurements to obtain the correlation.

1. Run both measurements (``NVMCCalMode = 1``) in separate directories with
   the same parameter file. Use the same nonnegative ``RndSeed``, sample count,
   update settings, MPI rank count, ``NSplitSize`` and thread count.
   Do not reoptimize between runs.
2. For the second run, change only the coefficient of the row of interest
   in ``bond.def`` from :math:`h_1` to :math:`h_2`. For example, changing
   the first data row above to ``0 1 0 0 0.8`` gives :math:`h_2-h_1=1`.
3. Read :math:`E_1,E_2` from column 1 of ``xxx_out_yyy.dat`` for matching
   block numbers. For each pair of blocks, compute

   .. math::

      \langle x_r B_{ij\sigma}\rangle
      = \frac{E_2-E_1}{h_2-h_1} \qquad (h_2\ne h_1).

In this example the energy difference gives :math:`\langle x_0 B_{01\uparrow}\rangle`.
In the sample's bonding orbital, :math:`B_{01\uparrow}` has eigenvalue 1,
so the result equals :math:`\langle x_0\rangle` in the same block.
For the spin sum, change the two coefficients for the same ``i j r`` by the
same amount. Estimate the statistical error from the variation of the paired
estimates across independent seeds. For the covariance, subtract
:math:`\langle x_r\rangle\langle B_{ij\sigma}\rangle` from the correlation.
Read the mean displacement from ``xxx_phonon_x_yyy.dat`` and sum the two
one-body Green functions requested with ``OneBodyG`` for both hopping directions.

**Anharmonic potential**

Add ``PhononAnharmonic anh.def`` to ``namelist.def``. The following
``anh.def`` adds :math:`-1.5x_0^2+0.25x_0^4` to the potential.

.. code-block:: text

    ======================
    NPhononAnharmonic 1
    ======================
    ======================
    ======================
    0 -1.5 0.25

-  Supply between one row and the number of modes. Displacement indices start
   at zero and must be unique. Omitted displacements receive no correction.
   If the displacement has units of length, the coefficients have units of
   energy per length squared and energy per length to the fourth power.
-  Each correction must be bounded below. Use :math:`b_r\geq 0`, with
   :math:`b_r>0` whenever :math:`\delta a_r<0`. The reader rejects a
   negative quadratic correction alone even if the total potential is stable.
-  For one oscillator with :math:`x=q/\sqrt{M\omega}`, set
   :math:`\delta a=a-M\omega^2/2` to obtain a total potential
   :math:`ax^2+bx^4`. Keep the reference frequency positive.
   With :math:`M=\omega=1` the example gives :math:`-x^2+x^4/4`,
   a double well with minima at :math:`x=\pm\sqrt{2}`.
-  The correction enters the energy, its second moment and the energy
   correlations used in optimization. It adds no variational parameters.
   Specify the same file for optimization and measurement because the saved
   parameters omit the potential. Request ``PhononHistogram`` separately
   to measure the distribution.

See ``samples/ElectronPhonon/DoubleWell`` for a working example.
Express the minima in :math:`q` and compare their positions with the
approximate reach :math:`\sqrt{2N+1}` of a basis of maximum order :math:`N`.
Vary the cutoff and reference frequency, adjusting the transformation and
quadratic correction to keep the physical potential fixed. Check convergence
of both the energy including the zero point and the displacement distribution.
When optimizing several higher-order coefficients together, a step size
that worked at low order may cause oscillations or leave no active parameters.
If the updates grow, restart from the initial state with a smaller
``DSROptStepDt`` and check the energy and column 2 of ``xxx_SRinfo.dat``.

At high orders, rare large displacements can account for most of the energy
variance. Short runs can underestimate the uncertainty or give an energy
below the ground-state value. Avoid selecting the lowest energy in the
optimization history. Run longer measurements with the saved parameters
held fixed. Vary the seed and the sample count to check that both the mean
and its estimated error are stable.

**Displacement distribution**

To measure a displacement distribution, add the following line to ``namelist.def``.

.. code-block:: text

    PhononHistogram hist.def

For example, ``hist.def`` below requests eight equal intervals for displacement 0.

.. code-block:: text

    ======================
    NPhononHistogram 1
    ======================
    ======================
    ======================
    0 8 -2.0 2.0

Use one or more rows with distinct, zero-based displacement indices.
Each row specifies a positive integer ``Nbin`` and finite limits ``Xmin < Xmax``.
The sum of ``Nbin + 2`` over all rows may be at most 1,048,576.
The edges must remain strictly increasing in double precision. The span,
each bin width and its reciprocal must be finite. The input is checked in
both modes. Only ``NVMCCalMode = 1`` accumulates and writes histograms.

The ModPara file accepts the following parameter.

-  ``DPhononSigma``

   **Type :** Double (default value: 1.5)

   **Description :** Width of the proposals for the oscillator coordinates. A
   new value of :math:`q_k` is drawn from a normal distribution of this width
   around the centre of the Gaussian part of the wave function for the current
   electron configuration (a value determined by :math:`\alpha` and
   :math:`\beta`). For width :math:`\sigma`, the offset from the centre
   is :math:`\sigma Z`. The Box–Muller transform generates the standard
   normal deviate :math:`Z`. The 32-bit uniform variate :math:`u` ranges
   from 0 to :math:`1-2^{-32}`, so the smallest value of :math:`U=1-u`
   passed to the logarithm is :math:`2^{-32}`.
   The maximum offset is therefore about 6.66 times the width.

   .. math::

      |Z|\leq\sqrt{-2\ln U}\leq\sqrt{-2\ln(2^{-32})}=\sqrt{64\ln 2}\simeq 6.66 .

   Let :math:`N` be the highest Hermite order across all modes. To sample
   the tails, mVMC requires the proposal to reach three units beyond the
   classical turning point :math:`\sqrt{2N+1}` of the harmonic oscillator.
   This gives the following lower bound.

   .. math::

      \sigma \geq \frac{\sqrt{2N+1}+3}{\sqrt{64\ln 2}} .

   For example, use
   0.711 for :math:`N=1`, 1.502 for :math:`N=24` or 1.81 for :math:`N=40`.
   The default satisfies this condition through order 23. If the width is
   too small, use the lower bound printed in the diagnostic or a larger value.

The oscillator coordinates and the electrons are updated in turn. The number of
proposals for the coordinates per sample is ``NVMCInterval`` :math:`\times`
(number of normal modes).

Initial values and restart
--------------------------

-  Without any specification the initial values are :math:`c_{k0}=1` and zero
   for the other :math:`c_{kn}`, :math:`\alpha` and :math:`\beta`.

-  The file ``***_opt.dat`` written by an optimization can be given on the
   command line (``vmc.out -e namelist.def output/zqp_opt.dat``); the oscillator
   parameters are read together with the electron parameters. This is how the
   parameters are passed to a calculation of physical quantities
   (``NVMCCalMode = 1``).

-  ``InPhononCoeff`` and ``InElePhProj`` read the separate files written by an
   optimization (``***_phonon_coeff_opt.dat``, ``***_eleph_proj_opt.dat``) as
   initial values. The format is that of ``InGutzwiller``. Every index is given
   once and the imaginary part is 0; the rows may be in any order. In
   ``InElePhProj`` the index of an :math:`\alpha` is its index in ``ElePhProj``,
   and the index of a :math:`\beta` is (number of :math:`\alpha`) + (its index
   in ``ElePhProjAux``). When ``***_opt.dat`` is given on the command line as
   well, it is read first and its values are replaced by those of these files.

-  To start from an electron state that was optimized without electron-phonon
   coupling, pass the files of that calculation (``***_orbital_opt.dat`` and so
   on) with ``InOrbital`` and the corresponding keywords. The oscillator
   parameters start from the initial values above. The file ``***_opt.dat`` of
   a calculation without coupling cannot be used, because the number of
   parameters differs.

Output files
------------

.. list-table::
   :widths: 35 65
   :header-rows: 1

   * - File name
     - Content
   * - xxx_out_yyy.dat
     - Mean energy, second moment and relative variance. The energy includes the oscillators and coupling and excludes the zero-point energy.
   * - xxx_phonon_x_yyy.dat
     - ``r`` :math:`\langle x_r \rangle` for all displacements, in a calculation of physical quantities.
   * - xxx_xinj_yyy.dat
     - ``r`` ``i`` :math:`\langle x_r n_i \rangle` for the pairs given in ``XiNj``.
   * - xxx_xixj_yyy.dat
     - ``r`` ``r'`` :math:`\langle x_r x_{r'} \rangle` for the pairs given in ``XiXj``.
   * - xxx_phonon_hist_yyy.dat
     - ``r j lo hi p density`` for each interval of ``PhononHistogram``.
   * - xxx_phonon_hist_tail_yyy.dat
     - ``r p_left p_right W`` for each requested displacement.
   * - \*\*\*_phonon_coeff_opt.dat
     - Optimized :math:`c_{kn}`. Written when ``NSROptItrSmp`` is 2 or larger.
   * - \*\*\*_eleph_proj_opt.dat
     - Optimized :math:`\alpha` followed by :math:`\beta`. Written when ``NSROptItrSmp`` is 2 or larger.
   * - xxx_time_zzz.dat
     - After the usual line, the acceptance ratio and the number of proposals of the oscillator coordinates.

Columns 1 and 2 of ``xxx_out_yyy.dat`` give the real and imaginary parts of
the mean energy :math:`E`. Column 3 gives :math:`M_2=\langle |E_{\rm loc}|^2\rangle`.
For real energies the variance is :math:`M_2-E^2`. Column 4 gives
:math:`(M_2-E^2)/E^2`, undefined at :math:`E=0`. Columns 5 and 6 give
:math:`\langle S_z\rangle` and :math:`\langle S_z^2\rangle`. Estimate the
statistical error separately from independent bin averages.

``OneBodyG`` and ``TwoBodyG`` include the electron-phonon correlation factor.
``TwoBodyGEx`` averages products of one-body Green functions formed on each
sample. Oscillator parameters also appear in ``***_opt.dat`` and ``xxx_var_zzz.dat``.

**Displacement distribution**

With ``PhononHistogram``, each measurement block produces two text files,
also with ``-b``. The files follow ``OutputDir``, ``CDataFileHead`` and
``NDataIdxStart``. Rows follow the input order, then the bin number ``j``
from 0, including empty bins. The coordinate is
:math:`x_r=\sum_k T_{kr}q_k`. The interval ``lo <= x_r < hi`` has
probability ``p`` equal to its sample weight divided by the total weight
``W`` of the block. The density ``p / (hi - lo)`` has units of inverse
displacement. The tail probabilities cover ``x_r < Xmin`` and ``x_r >= Xmax``.
Rounding of interior bin edges can vary across platforms. For post-processing,
use the ``lo`` and ``hi`` columns in the output. They give the exact edges used
to assign samples to bins.

.. math::

   p_{\rm left}+\sum_j P_j(\mathrm{hi}_j-\mathrm{lo}_j)+p_{\rm right}=1,
   \qquad P_j=\frac{p_j}{\mathrm{hi}_j-\mathrm{lo}_j}.

To combine blocks with identical intervals, weight each probability by
the corresponding ``W``. See ``samples/ElectronPhonon/Displacement`` for
an example with two Gaussian distributions.

Supported range
---------------

mVMC checks the following conditions when reading the input.

-  Use real parameters, fixed particle number and conserved :math:`S_z`
   (``Orbital`` or ``OrbitalAntiParallel``), with no local spins. Initial orbital
   amplitudes must be real and finite after ``InOrbital`` or other overrides.
   Each ``TransSym`` weight used in the projection must be real and may be negative.

-  In ``OneBodyG``, ``TwoBodyG`` and ``TwoBodyGEx`` the spins must match within
   each creation and annihilation pair. Use rows such as ``i 0 j 0 k 1 l 1``.
   Two spin flips, as in ``i 0 j 1 k 1 l 0``, are unsupported even if they
   conserve total :math:`S_z`.

-  Set ``NExUpdatePath`` to 0 or 1. Use ``NVMCCalMode = 0`` for optimization
   or ``NVMCCalMode = 1`` for measurements.

-  Direct SR supports ``NStore`` 0 and 1. Split projection (``NSplitSize > 1``)
   requires ``NSRCG = 0``. SR-CG (``NSRCG`` 1 and 2) requires ``NSplitSize = 1``.
   MPI also supports multiple input groups (``-m``).

-  You can use ``reweight``, binary parameter output (``-b``) and ``OutputDir``.

The following cannot be used.

-  Complex variational parameters, ``OrbitalGeneral``, ``OrbitalParallel``,
   ``NGrandCanonical``, BackFlow, RBM, ``Twist``, optimization of ``OptTrans``,
   the Lanczos method and ``InUpdateWeight``.

-  ``Exchange``, ``PairHop``, ``InterAll``, ``NBodyInterAll``, ``AnomalousTerm``,
   ``NBodyG``, ``AnomalousG`` and a ``Trans`` that flips the spin.

-  A build with the blocked Pfaffian update (``PFAFFIAN_BLOCKED=ON`` in CMake).
   Build with ``PFAFFIAN_BLOCKED=OFF`` (the default) to use this feature.

-  Two-body correlation factors between electrons and displacements.

Warnings
--------

The calculation continues after either warning below. For each kind,
mVMC prints the first five occurrences and the final count to standard error.

-  ``sampling N: fewer than 0.001 of the updates were accepted ...``

   At least one chain accepted fewer than 0.1% of electron or phonon
   proposals. Check :math:`\alpha`, ``DPhononSigma`` and ``xxx_time_zzz.dat``
   before using the averages. The test pools hops with exchanges and all
   phonon modes with each other. It can miss a chain with only exchanges or a
   single frozen mode. Compare densities and displacements across seeds and
   initial states.

-  ``SR update N: DSROptRedCut = ... removed A of the B optimized parameters ...``

   The cut removed more than half the candidate parameters. Electronic
   and phonon diagonal elements of the overlap matrix can differ by orders
   of magnitude, so even the default cut (0.001) can halt optimization.
   Columns 2 and 4 of ``xxx_SRinfo.dat`` give the active and removed counts.
   If all parameters are fixed or removed, both solvers skip the update and
   warn once. A skipped step does not establish convergence.

Practical notes
---------------

-  **DSROptRedCut**  If the warning about removing many parameters persists,
   reduce ``DSROptRedCut``. With a very small cutoff and poor sampling, the SR
   matrix can lose positive definiteness (``StcOpt info=...``). In that case,
   increase the cutoff slightly or try a different initial state.

-  **Strong coupling**  To avoid a higher local minimum, start from
   ``***_opt.dat`` at weaker coupling and increase the coupling in steps.

-  **CG iteration limit**  For ``NSROptCGMaxIter`` of zero or less, the limit
   equals the active count after applying the optimization flags and
   ``DSROptRedCut``. Increase the limit if CG fails to converge.

-  **Uniform displacement**  Consider :math:`L` sites with a fixed number
   of electrons :math:`N_e`, :math:`T=I`, local coupling
   :math:`g_{ri}=g\delta_{ri}` and the same frequency :math:`\omega` for
   every mode. The conversion below assumes :math:`\Delta V=0` and an SSH
   term invariant under a uniform displacement. This includes zero SSH
   coupling and coupling only to displacement differences.
   Set ``PhononShift`` to :math:`s=gN_e/L` at every site to
   remove the uniform displacement. For corresponding states, convert
   shifted results (subscript :math:`s`) to unshifted results (subscript 0)
   using

   .. math::

      E_0 = E_s - \frac{g^2 N_e^2}{2\omega L},\qquad
      \langle x_i\rangle_0 = \langle x_i\rangle_s - \frac{s}{\omega} .

   With unequal frequencies the energy difference can depend on the electron
   configuration. Independent optimizations with a truncated Hermite expansion
   can also give different variational errors in the two coordinate systems.

-  **Static displacement**  The coefficient :math:`\beta_r` of the term
   linear in displacement in the exponent can describe static distortions.
   Read the mean displacement from ``xxx_phonon_x_yyy.dat``.

-  **Proposal width**  Vary the width and verify that the energy,
   :math:`\langle x\rangle` and :math:`\langle x^2\rangle` agree within
   statistical errors. The acceptance ratio alone is insufficient.

.. _electronphonon_ref:

References
----------

[Ohgoe-Imada 2014] T. Ohgoe and M. Imada, Phys. Rev. B **89**, 195139 (2014).
