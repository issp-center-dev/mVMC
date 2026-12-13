.. include:: ../../bib/ref.txt

.. _electronphonon:

Electron-phonon coupling (Holstein type)
========================================

Models in which the electron density couples linearly to lattice displacements
(Holstein type) can be calculated in the expert mode. The lattice is a set of
harmonic oscillators, and the variational wave function is the product of the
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
     + \sum_{r,i} g_{ri}\, x_r\, n_i - \sum_{r} s_r\, x_r ,
   \qquad x_r = \sum_{k} T_{kr}\, q_k

-  :math:`H_{\rm el}` is the Hamiltonian of the electrons. The terms that can be
   used are ``Trans`` (real and spin conserving), ``CoulombIntra``,
   ``CoulombInter`` and ``Hund``.

-  :math:`q_k` is the dimensionless coordinate of normal mode :math:`k`. For an
   oscillator with mass :math:`M`, frequency :math:`\omega` and physical
   coordinate :math:`Q`, :math:`q = \sqrt{M\omega}\,Q`; in terms of creation and
   annihilation operators, :math:`q = (b + b^{\dagger})/\sqrt{2}`. The expression
   in the parentheses equals :math:`\omega_k b_k^{\dagger} b_k`, so **the energy
   does not include the zero-point energy of the oscillators**. Add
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

Every file starts with five header lines; the second one is ``label count``
(the label is an arbitrary string). All indices start from 0. A data row has
exactly the listed columns; additional columns or rows and values that are not
numbers are input errors.

.. list-table::
   :widths: 18 20 30 32
   :header-rows: 1

   * - Keyword
     - Count
     - Data rows
     - Description
   * - PhononOmega
     - number of normal modes
     - ``k`` ``omega``
     - Required. Frequency :math:`\omega_k` (positive).
   * - PhononFT
     - square of the number of normal modes
     - ``k`` ``r`` ``T``
     - Required. :math:`T_{kr}`; every pair once.
   * - PhononCoeff
     - total number of coefficients
     - ``k`` ``n`` ``idx``, then ``idx`` ``flag``
     - Required. Index of :math:`c_{kn}` and optimization flag. The indices run over :math:`k` in increasing order and, for each :math:`k`, over :math:`n` from 0.
   * - EPCoupling
     - number of rows
     - ``r`` ``i`` ``g``
     - Coupling :math:`g_{ri}`. Pairs that are not listed are 0. A pair may be listed once.
   * - PhononShift
     - number of normal modes
     - ``r`` ``s``
     - :math:`s_r`. Zero if the keyword is absent.
   * - ElePhProj
     - number of :math:`\alpha`
     - ``i`` ``r`` ``idx``, then ``idx`` ``flag``
     - Index of :math:`\alpha_{ir}` and optimization flag. Every pair once; several pairs may share an index. Without the keyword :math:`\alpha` is not used.
   * - ElePhProjAux
     - number of :math:`\beta`
     - ``r`` ``idx``, then ``idx`` ``flag``
     - Index of :math:`\beta_r` and optimization flag. Without the keyword :math:`\beta` is not used.
   * - XiNj
     - number of rows
     - ``output index`` ``r`` ``i``
     - :math:`\langle x_r n_i \rangle` to be measured.
   * - XiXj
     - number of rows
     - ``output index`` ``r`` ``r'``
     - :math:`\langle x_r x_{r'} \rangle` to be measured.
   * - InPhononCoeff
     - as PhononCoeff
     - ``idx`` ``real`` ``imaginary``
     - Initial values of :math:`c_{kn}` (see "Initial values and restart").
   * - InElePhProj
     - number of :math:`\alpha` plus number of :math:`\beta`
     - ``idx`` ``real`` ``imaginary``
     - Initial values of :math:`\alpha` followed by :math:`\beta`.

An optimization flag of 1 means that the parameter is optimized, 0 that it is
fixed.

An example for two sites and two normal modes (highest order 1) follows. Here
:math:`\alpha` is reduced to two parameters: the same site (index 0) and the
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

The ModPara file accepts the following parameter.

-  ``DPhononSigma``

   **Type :** Double (default value: 1.5)

   **Description :** Width of the proposals for the oscillator coordinates. A
   new value of :math:`q_k` is drawn from a normal distribution of this width
   around the centre of the Gaussian part of the wave function for the current
   electron configuration (a value determined by :math:`\alpha` and
   :math:`\beta`). A proposal reaches at most :math:`6.66 \times`
   ``DPhononSigma`` from the centre. To cover the extent of the Hermite function
   of the highest order :math:`N`, the width has to be at least
   :math:`(\sqrt{2N+1}+3)/6.66` (0.711 for :math:`N=1`, 1.80 for
   :math:`N=40`); a smaller value is an input error. The default satisfies
   this condition up to the highest order 23.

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
     - Energy (without the zero-point energy) and its variance, including the oscillators and the coupling.
   * - xxx_phonon_x_yyy.dat
     - ``r`` :math:`\langle x_r \rangle` for all displacements, in a calculation of physical quantities.
   * - xxx_xinj_yyy.dat
     - ``r`` ``i`` :math:`\langle x_r n_i \rangle` for the pairs given in ``XiNj``.
   * - xxx_xixj_yyy.dat
     - ``r`` ``r'`` :math:`\langle x_r x_{r'} \rangle` for the pairs given in ``XiXj``.
   * - \*\*\*_phonon_coeff_opt.dat
     - Optimized :math:`c_{kn}`. Written when ``NSROptItrSmp`` is 2 or larger.
   * - \*\*\*_eleph_proj_opt.dat
     - Optimized :math:`\alpha` followed by :math:`\beta`. Written when ``NSROptItrSmp`` is 2 or larger.
   * - xxx_time_zzz.dat
     - After the usual line, the acceptance ratio and the number of proposals of the oscillator coordinates.

The one-body and two-body Green functions (``OneBodyG``, ``TwoBodyG``) include
the correlation factor between the electrons and the displacements. The
oscillator parameters also appear in ``***_opt.dat`` and ``xxx_var_zzz.dat``.

Supported range
---------------

The feature can be used under the following conditions. Settings outside them
are reported as errors when the input is read.

-  Real variational parameters, a fixed number of particles and conserved
   :math:`S_z` (``Orbital`` or ``OrbitalAntiParallel``). Local spins cannot be
   treated.

-  Electron updates with ``NExUpdatePath`` 0 or 1.

-  Optimization (``NVMCCalMode = 0``) and calculation of physical quantities
   (``NVMCCalMode = 1``). The SR method works with the direct solver (``NStore``
   0 and 1) and with the CG solver (``NSRCG`` 1 and 2).

-  MPI parallelization, including ``NSplitSize`` of 2 or more and the option
   ``-m`` for several inputs in one run.

-  ``reweight``, the binary output of the parameters (``-b``) and ``OutputDir``.

The following cannot be used.

-  Complex variational parameters, ``OrbitalGeneral``, ``OrbitalParallel``,
   ``NGrandCanonical``, BackFlow, RBM, ``Twist``, optimization of ``OptTrans``,
   the Lanczos method and ``InUpdateWeight``.

-  ``Exchange``, ``PairHop``, ``InterAll``, ``NBodyInterAll``, ``AnomalousTerm``,
   ``NBodyG``, ``AnomalousG`` and a ``Trans`` that flips the spin.

-  A build with the blocked Pfaffian update (``PFAFFIAN_BLOCKED=ON`` in CMake).
   Build with ``PFAFFIAN_BLOCKED=OFF`` (the default) to use this feature.

-  Models in which the displacement couples to the hopping (SSH type), and
   two-body correlation factors between electrons and displacements.

Warnings
--------

The following warnings may appear on the standard error output. The
calculation continues in both cases. The first five occurrences of each kind
are printed, and the totals are printed at the end of the calculation.

-  ``sampling N: fewer than 0.001 of the updates were accepted ...``

   In one sampling, a Markov chain accepted fewer than 0.001 of the electron
   updates or of the updates of the oscillator coordinates. The averages of
   that sampling are not reliable. For the electrons, a likely cause is a large
   :math:`\alpha` with which the electron configuration can no longer move; for
   the oscillators, a ``DPhononSigma`` far from the width of the wave function.
   The acceptance ratios are also written to ``xxx_time_zzz.dat``.

-  ``SR update N: DSROptRedCut = ... removed A of the B optimized parameters ...``

   In an update of the SR method, more than half of the optimized parameters
   were removed from the update by ``DSROptRedCut``. The diagonal elements of
   the overlap matrix of the oscillator parameters can differ by orders of
   magnitude from those of the electron parameters. With the default value
   (0.001) most parameters may then be removed, and the optimization stops
   before it has converged. The number of removed parameters is the fourth
   column of ``xxx_SRinfo.dat``.

Practical notes
---------------

-  **DSROptRedCut**  When the warning above persists, reduce ``DSROptRedCut``.
   In a four-site example the energy decreased by 0.03 to 0.3 with
   :math:`10^{-10}`. With a very small value the matrix of the SR method can
   lose positive definiteness when the sampling is poor, and the calculation
   stops (``StcOpt info=...``). In that case return to about :math:`10^{-6}` or
   change the initial values.

-  **Strong coupling**  An optimization that starts from the state without
   coupling can end in a different local minimum with a higher energy. Start
   from the result of an optimization at a weaker coupling (``***_opt.dat``)
   and increase the coupling in steps.

-  **Iteration limit of the CG solver**  The default of ``NSROptCGMaxIter`` is
   the number of parameters. For small systems with a few tens of parameters
   the solver may stop without convergence at this limit; increase
   ``NSROptCGMaxIter`` in that case.

-  **Uniform displacement**  For a coupling of the form
   :math:`g\sum_i x_i n_i`, the uniform displacement couples to the total
   number of electrons only. With ``PhononShift`` set to :math:`g \times`
   (average number of electrons per site) the coordinates stay around zero and
   can be represented by a Hermite expansion of low order. The energy changes
   by a constant.

-  **Static displacement**  A state with a static lattice distortion, such as a
   charge order, is calculated stably when the distortion is represented by
   :math:`\beta_r`.

-  **Proposal width**  Do not judge by the acceptance ratio alone. Check that
   the energy, :math:`\langle x \rangle` and :math:`\langle x^2 \rangle` do not
   change when the width is changed.

.. _electronphonon_ref:

References
----------

[Ohgoe-Imada 2014] T. Ohgoe and M. Imada, Phys. Rev. B **89**, 195139 (2014).
