.. include:: ../../bib/ref.txt

.. _HowToExpert:

Input files for Expert mode
===========================

In this section, detailed input files (\*.def) are explained. Input
files are categorized by the following six parts. The files that are
listed in parentheses correspond to the file made by vmcdry.out.

(1) List:

    No keyword (namelist.def): This file is a list of input file names
    with keywords. Each keywords is fixed, but file names are free to
    be determined.

(2) Basic parameters:

    **ModPara** (modpara.def): Set the parameters for basic parameters
    such as site number, electron number, Lanczos step *etc*.
    **LocSpin (locspn.def)**: Set the location of local spin.

(3) Hamiltonian:

    Hamiltonian for mVMC is denoted by

    .. math::

       \begin{aligned}
       {\cal H}&={\cal H}_T+{\cal H}_U+{\cal H}_V+{\cal H}_H+{\cal H}_E+{\cal H}_P+{\cal H}_I,\\
       {\cal H}_T&=-\sum_{i, j}\sum_{\sigma_1, \sigma_2}t_{ij\sigma_1\sigma_2} c_{i\sigma_1}^{\dagger}c_{j\sigma_2},\\
       {\cal H}_U&=\sum_{i} U_i n_ {i \uparrow}n_{i \downarrow},\\
       {\cal H}_V&=\sum_{i,j} V_{ij}n_ {i}n_{j},\\
       {\cal H}_H&=-\sum_{i,j}J_{ij}^{\rm Hund} (n_{i\uparrow}n_{j\uparrow}+n_{i\downarrow}n_{j\downarrow}),\\
       {\cal H}_E&=\sum_{i,j}J_{ij}^{\rm Ex} (c_ {i \uparrow}^{\dagger}c_{j\uparrow}c_{j \downarrow}^{\dagger}c_{i  \downarrow}+c_ {i \downarrow}^{\dagger}c_{j\downarrow}c_{j \uparrow}^{\dagger}c_{i  \uparrow}),\\
       {\cal H}_P&=\sum_{i,j}J_{ij}^{\rm Pair} c_ {i \uparrow}^{\dagger}c_{j\uparrow}c_{i \downarrow}^{\dagger}c_{j  \downarrow},\\
       {\cal H}_I&=\sum_{i,j,k,l}\sum_{\sigma_1,\sigma_2, \sigma_3, \sigma_4}
       I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}c_{i\sigma_1}^{\dagger}c_{j\sigma_2}c_{k\sigma_3}^{\dagger}c_{l\sigma_4}, \end{aligned}

    as the format of interactions for electron system. Here, we
    define the charge density operator with spin :math:`\sigma` at
    site :math:`i` as
    :math:`n_{i \sigma}=c_{i\sigma}^{\dagger}c_{i\sigma}` and the total
    charge density operator at site :math:`i` as
    :math:`n_i=n_{i\uparrow}+n_{i\downarrow}`. Each parameters are
    specified by the following files, respectively;

    **Trans (trans.def)**: :math:`t_{ij\sigma_1\sigma_2}` in
    :math:`{\cal H}_T`,

    **CoulombIntra (coulombintra.def)**: :math:`U_i` in
    :math:`{\cal H}_U`,

    **CoulombInter (coulombinter.def)**: :math:`V_{ij}` in
    :math:`{\cal H}_V`,

    **Hund (hund.def)**: :math:`J_{ij}^{\rm Hund}` in
    :math:`{\cal H}_H`,

    **Exchange (exchange.def)**: :math:`J_{ij}^{\rm Ex}` in
    :math:`{\cal H}_E`,

    **PairHop**: :math:`J_{ij}^{\rm Pair}` in :math:`{\cal H}_P`,

    **InterAll**: :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}` in
    :math:`{\cal H}_I`,

    **NBodyInterAll (nbodyinterall.def)**: variable-order
    :math:`N`-body interaction terms for the Hamiltonian.

    **AnomalousTerm (anomalousterm.def)**: pair-creation and
    pair-annihilation terms for the grand-canonical Hamiltonian.

    .. rubric:: t-J model input convention

    For a t-J model with the physical convention

    .. math::

       {\cal H}_{tJ} = -\sum_{i,j,\sigma} t_{ij}
       {\tilde c}_{i\sigma}^{\dagger}{\tilde c}_{j\sigma}
       + \sum_{i,j} J_{ij}\left({\boldsymbol S}_i\cdot{\boldsymbol S}_j
       - \frac{1}{4}n_i n_j\right),

    where the tilde denotes the no-double-occupancy Hilbert space, use
    the ``Trans``, ``CoulombInter``, ``Hund``, and ``Exchange`` files;
    this is not an ``InterAll`` input.
    With the sign convention of the Hamiltonian above, a positive
    physical coupling :math:`J_{ij}` is represented by

    .. math::

       V_{ij}=-\frac{J_{ij}}{2}, \qquad
       J_{ij}^{\rm Hund}=-\frac{J_{ij}}{2}, \qquad
       J_{ij}^{\rm Ex}=-\frac{J_{ij}}{2}.

    Here ``Hund`` and ``Exchange`` together with
    :math:`V_{ij}=-J_{ij}/4` give
    :math:`J_{ij}{\boldsymbol S}_i\cdot{\boldsymbol S}_j`, because
    :math:`S_i^z S_j^z = \frac{1}{2}(n_{i\uparrow}n_{j\uparrow}+n_{i\downarrow}n_{j\downarrow})-\frac{1}{4}n_i n_j`, and the
    remaining :math:`-J_{ij}/4` of :math:`V_{ij}` gives
    :math:`-\frac{1}{4}J_{ij}n_i n_j`. For a t-J model without the
    :math:`-\frac{1}{4}n_i n_j` term, use :math:`V_{ij}=-J_{ij}/4`.

    The t-J update path must also be selected by ``NExUpdatePath`` in
    ``modpara.def``. The current t-J update paths do not support
    ``BackFlow`` or ``LocSpin`` inputs. Since double occupancy is
    excluded, the electron number must not exceed the number of sites.
    For ``NExUpdatePath=4``, spin hopping needs at least one empty site,
    so ``Ncond < Nsite`` (or ``2*Nelectron < Nsite``) is required.
    For ``NExUpdatePath=5``, ``Ncond <= Nsite`` (or
    ``2*Nelectron <= Nsite``) is allowed.

(4) Variational parameters to be optimized:

    The variational parameters to be optimized are specified by using
    this categorized files. In mVMC, the variational wave function is
    given as

    .. math::

       \begin{aligned}
       |\psi \rangle &= {\cal N}_{General RBM} {\cal P}_G{\cal P}_J{\cal P}_{SJ}{\cal P}_{d-h}^{(2)}{\cal P}_{d-h}^{(4)}{\cal L}^S{\cal L}^K{\cal L}^P |\phi_{\rm pair} \rangle,\\
       {\cal P}_G&=\exp\left[ \sum_i g_i n_{i\uparrow} n_{i\downarrow} \right],\\
       {\cal P}_J&=\exp\left[\frac{1}{2} \sum_{i\neq j} v_{ij} (n_i-1)(n_j-1)\right],\\
       {\cal P}_{SJ}&=\exp\left[\sum_{i<j} v^s_{ij} m_i m_j\right],\\
       {\cal P}_{d-h}^{(2)}&= \exp \left[ \sum_t \sum_{n=0}^2 (\alpha_{2nt}^d \sum_{i}\xi_{i2nt}^d+\alpha_{2nt}^h \sum_{i}\xi_{i2nt}^h)\right],\\
       {\cal P}_{d-h}^{(4)}&= \exp \left[ \sum_t \sum_{n=0}^4 (\alpha_{4nt}^d \sum_{i}\xi_{i4nt}^d+\alpha_{4nt}^h \sum_{i}\xi_{i4nt}^h)\right],\\
       {\cal N}_{\rm General RBM}&= \exp \left[ \sum_i a_{i\sigma} n_{i\sigma} \right] \prod_k^{N_h} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right],\\
       {\cal L}_S&=\frac{2S+1}{8 \pi^2}\int d\Omega P_s(\cos \beta) \hat{R}(\Omega),\\
       {\cal L}_K&=\frac{1}{N_s}\sum_{{\boldsymbol R}}e^{i {\boldsymbol K} \cdot{\boldsymbol R} } \hat{T}_{\boldsymbol R},\\
       {\cal L}_P&=\sum_{\alpha}p_{\alpha} \hat{G}_{\alpha},\end{aligned}

    where :math:`\Omega=(\alpha, \beta, \gamma)` is the Euler angle,
    :math:`\hat{R}(\Omega)` is the rotational operator, :math:`P_S(x)`
    is the :math:`S`-th polynomial, :math:`{\boldsymbol K}` is the momentum
    operator of the whole system and :math:`\hat{T}_{\boldsymbol R}` is the
    translational operators corresponding to the translational vector
    :math:`{\boldsymbol R}`, :math:`\hat{G}_{\alpha}` is the point group
    operator, and :math:`p_\alpha` is the parity operator,
    respectively. For the spin Jastrow factor,
    :math:`m_i=n_{i\uparrow}-n_{i\downarrow}`. The details of
    :math:`{\cal P}_{d-h}^{(2)}` and
    :math:`{\cal P}_{d-h}^{(4)}` are shown in
    [Tahara2008_ ]. The one body part of the
    wavefunction is represented as the pair function of the real
    space:

    .. math::

       |\phi_{\rm pair} \rangle = \left[\sum_{i, j=1}^{N_s}
       \sum_{\sigma_1, \sigma_2}f_{i\sigma_1j \sigma_2}
       c_{i\sigma_1}^{\dagger}c_{j\sigma_2}^{\dagger} \right]^{N/2}|0 \rangle,

    where :math:`N` is the number of electrons and :math:`N_s` is the
    number of sites. The setting for optimizing variational parameters
    or not is given by the following files (the parameters for
    :math:`{\cal L}_S` are specified in the **ModPara** file).

    **Gutzwiller (gutzwilleridx.def)**: Set the target parameters
    :math:`g_i` in :math:`{\cal P}_G` to be optimized.

    **Jastrow (jastrowidx.def)**: Set the target parameters
    :math:`v_{ij}` in :math:`{\cal P}_J` to be optimized.

    **SpinJastrow (spinjastrow.def)**: Set the target parameters
    :math:`v^s_{ij}` in :math:`{\cal P}_{SJ}` to be optimized.

    **BFRange (rangebf.def)**: Set the neighbor list and distance
    shells used by the BackFlow correlation.

    **BF (bf.def)**: Set BackFlow parameter groups and optimization
    flags.

    **DH2**: Set the target 2-site doublon-holon correlation factor
    :math:`\alpha_{2nt}^{d(h)}` in :math:`{\cal P}_{d-h}^{(2)}` to be
    optimized.

    **DH4**: Set the target 4-site doublon-holon correlation factor
    :math:`\alpha_{4nt}^{d(h)}` in :math:`{\cal P}_{d-h}^{(4)}` to be
    optimized.

    **GeneralRBM_PhysLayer**: Set the target variational parameters :math:`a_{i\sigma}` in the RBM correlation factor :math:`{\cal N}_{\rm General RBM}`.

    **GeneralRBM_HiddenLayer**: Set the target variational parameters :math:`h_{k}` in the RBM correlation factor :math:`{\cal N}_{\rm General RBM}`.

    **GeneralRBM_PhysHidden**: Set the target variational parameters :math:`W_{i\sigma k}` in the RBM correlation factor :math:`{\cal N}_{\rm General RBM}`.

    **Orbital/OrbitalAntiParallel (orbitalidx.def)**: Set the pair
    orbital with anti-parallel spins :math:`f_{i\uparrow j\downarrow}`
    in :math:`|\phi_{\rm pair} \rangle` to be optimized.

    **OrbitalParallel**: Set the pair orbital with anti-parallel spins
    :math:`f_{i\sigma j\sigma}` in :math:`|\phi_{\rm pair} \rangle` to
    be optimized.

    **OrbitalGeneral**: Set the pair orbital with anti-parallel spins
    :math:`f_{i\sigma j\sigma'}` in :math:`|\phi_{\rm pair} \rangle`
    to be optimized.

    **TransSym (qptransidx.def)**: Set the the momentum projection
    operators :math:`{\cal L}_K` and the lattice translational
    projection operators :math:`{\cal L}_P`.

(5) Initial variational parameters:

    Set the initial values of the variational parameters. When the
    keyword is not setting, the corresponding parameters are given by
    random values as default values.

    **InGutzwiller**: Set the initial values of :math:`g_i` in
    :math:`{\cal P}_G`.

    **InJastrow**: Set the initial values of :math:`v_{ij}` in
    :math:`{\cal P}_J`.

    **InSpinJastrow**: Set the initial values of :math:`v^s_{ij}` in
    :math:`{\cal P}_{SJ}`.

    **InDH2**: Set the initial values of :math:`\alpha_{2nt}^{d(h)}`
    in :math:`{\cal P}_{d-h}^{(2)}`.

    **InDH4**: Set the initial values of :math:`\alpha_{4nt}^{d(h)}`
    in :math:`{\cal P}_{d-h}^{(4)}`.

    **InGeneralRBM_PhysLayer**: Set the initial values of :math:`a_{i\sigma}` in the RBM correlation factor :math:`{\cal N}_{\rm General RBM}`.

    **InGeneralRBM_HiddenLayer**: Set the initial values of :math:`h_{k}` in the RBM correlation factor :math:`{\cal N}_{\rm General RBM}`.

    **InGeneralRBM_PhysHidden**: Set the initial values of :math:`W_{i\sigma k}` in the RBM correlation factor :math:`{\cal N}_{\rm General RBM}`.

    **InOrbital /InOrbitalAntiParallel**: Set the initial values of
    :math:`f_{i\uparrow j\downarrow}` in
    :math:`|\phi_{\rm pair} \rangle`.

    **InOrbitalParallel**: Set the initial values of
    :math:`f_{i\sigma j\sigma}` in :math:`|\phi_{\rm pair} \rangle`.

    **InOrbitalGeneral**: Set the initial values of
    :math:`f_{i\sigma j\sigma'}` in :math:`|\phi_{\rm pair} \rangle`.

(6) Output:

    **OneBodyG (greenone.def)**: Set the components of one-body green
    functions to output.

    **TwoBodyG (greentwo.def)**: Set the components of two-body green
    functions to output.

    **NBodyG (nbodyg.def)**: Set the components of :math:`N`-body
    correlation functions to output.

    **AnomalousG (anomalousg.def)**: Set the pair-creation and
    pair-annihilation expectation values to output in grand-canonical mode.

    **Twist (twist.def)**: Set the components of twist operators to
    output.

(7) Others:

    **Lattice (lattice.def)**: Set the position of each site.

.. _InputFileList:

List file for Input files (namelist.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file determines input filenames correlated with keywords. An
example of the file format is shown as follows.

::

    ModPara  modpara.def
    LocSpin  zlocspn.def
    Trans    ztransfer.def
    InterAll zinterall.def
    LsTrans  zlstrans.def
    LsInterAll zlsinterall.def
    NBodyInterAll nbodyinterall.def
    AnomalousTerm anomalousterm.def
    Orbital orbitalidx.def
    OneBodyG zcisajs.def
    TwoBodyG	zcisajscktaltdc.def
    NBodyG nbodyg.def
    AnomalousG anomalousg.def
    InUpdateWeight updateweight.def

File format
^^^^^^^^^^^

[string01] [string02]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type

   **Description :** Select a word from keywords.

-  [ string02 ]

   **Type :** string-type

   **Description :** An input filename which is correlated with
   keywords.

User rules
^^^^^^^^^^

-  After setting keywords at [string 01], half-width state is needed for
   writing a filename. You can set the filename freely.

-  Keywords for input files are shown in Table [Table:Defs].

-  Essential keywords are "CalcMod", "ModPara" , "LocSpin", "Orbital"
   and "TransSym".

-  Keywords can be set in random order.

-  If keywords or filenames are incorrect, the program is terminated.

-  When the head of line is ``#``, the line is skipped.

.. list-table::
   :widths: 30 70
   :header-rows: 1

   * - Keywords
     - Details for corresponding files
   * - ModPara :math:`^*`
     - Parameters for calculation.
   * - LocSpin :math:`^*`
     - Configurations of the local spins for Hamiltonian.
   * - Trans
     - Transfer and chemical potential for Hamiltonian.
   * - InterAll
     - Two-body interactions for Hamiltonian.
   * - LsTrans
     - One-body part of an independent Lanczos operator :math:`H'`.
   * - LsInterAll
     - Two-body part of an independent Lanczos operator :math:`H'`.
   * - NBodyInterAll
     - Variable-order :math:`N`-body interactions for Hamiltonian.
   * - AnomalousTerm
     - Pair-creation and pair-annihilation terms for the grand-canonical Hamiltonian.
   * - CoulombIntra
     - CoulombIntra interactions.
   * - CoulombInter
     - CoulombInter interactions.
   * - Hund
     - Hund couplings.
   * - PairHop
     - Pair hopping couplings.
   * - Exchange
     - Exchange couplings.
   * - Gutzwiller
     - Gutzwiller factors.
   * - Jastrow
     - Charge Jastrow factors.
   * - SpinJastrow
     - Spin Jastrow factors.
   * - BFRange
     - Neighbor list and distance shells for BackFlow.
   * - BF
     - BackFlow parameter groups and optimization flags.
   * - DH2
     - 2-site doublon-holon correlation factors.
   * - DH4
     - 4-site doublon-holon correlation factors.
   * - GeneralRBM_PhysLayer
     - A part of the general RBM correlation factor including variational parameters in a physical layer :math:`\alpha_{i\sigma}`.
   * - GeneralRBM_HiddenLayer
     - A part of the general RBM correlation factor including variational parameters in a hidden layer :math:`h_{k}`.
   * - GeneralRBM_PhysHidden
     - A part of the general RBM correlation factor including variational parameters which connect physical and hidden layers :math:`W_{i\sigma k}`.
   * - Orbital :math:`^*`
     - Pair orbital factors with anti-parallel spins :math:`f_{i\uparrow j\downarrow}`.
   * - OrbitalAntiParallel
     - Pair orbital factors with anti-parallel spins :math:`f_{i\uparrow j\downarrow}`.
   * - OrbitalParallel
     - Pair orbital factors with parallel spins :math:`f_{i\sigma j\sigma}`.
   * - OrbitalGeneral
     - Pair orbital factors :math:`f_{i\sigma_1 j\sigma_2}`.
   * - TransSym :math:`^*`
     - Translational and lattice symmetry operation.
   * - InUpdateWeight
     - Optional relative weights for local-update kernels.
   * - InGutzwiller
     - Initial values of Gutzwiller factors.
   * - InJastrow
     - Initial values of charge Jastrow factors.
   * - InSpinJastrow
     - Initial values of spin Jastrow factors.
   * - InDH2
     - Initial values of 2-site doublon-holon correlation factors.
   * - InDH4
     - Initial values of 4-site doublon-holon correlation factors.
   * - InGeneralRBM_PhysLayer
     - Initial values of variational parameters of the general RBM correlation factors in a physical layer :math:`\alpha_{i\sigma}`.
   * - InGeneralRBM_HiddenLayer
     - Initial values of variational parameters of the general RBM correlation factors in a hidden layer :math:`h_{k}`.
   * - InGeneralRBM_PhysHidden
     - Initial values of variational parameters of the general RBM correlation factors which connect physical and hidden layers :math:`W_{i\sigma k}`.
   * - InOrbital
     - Initial values of pair orbital factors :math:`f_{i\uparrow j\downarrow}`.
   * - InOrbitalAntiParallel
     - Initial values of pair orbital factors :math:`f_{i\uparrow j\downarrow}`.
   * - InOrbitalParallel
     - Initial values of pair orbital factors :math:`f_{i\sigma j\sigma}`.
   * - InOrbitalGeneral
     - Initial values of pair orbital factors :math:`f_{i\sigma_1 j\sigma_2}`.
   * - OneBodyG
     - Output components for Green functions :math:`\langle c_{i\sigma}^{\dagger}c_{j\sigma}\rangle`
   * - TwoBodyG
     - Output components for Correlation functions :math:`\langle c_{i\sigma}^{\dagger}c_{j\sigma}c_{k\tau}^{\dagger}c_{l\tau}\rangle`
   * - NBodyG
     - Output components for :math:`N`-body correlation functions :math:`\langle \prod_{a=1}^{N} c_{i_a\sigma_a}^{\dagger} c_{j_a\tau_a} \rangle`
   * - AnomalousG
     - Output components for grand-canonical pair-creation and pair-annihilation expectation values.
   * - Twist
     - Output components for Twist operators :math:`\langle \exp ( i 2\pi \sum_{i\sigma} \sum_{\mu=x,y,z} c^{(\alpha)\mu }_{i\sigma } \mu_{i} n_{i\sigma} ) \rangle`
   * - Lattice
     - Position of each site.
   * - PhononOmega, PhononFT, PhononCoeff, EPCoupling, PhononShift, ElePhProj, ElePhProjAux, XiNj, XiXj, PhononHistogram, PhononAnharmonic, OffDiagEPCoupling, InPhononCoeff, InElePhProj
     - Model, variational parameters, measured quantities and initial values of the electron-phonon coupling (Holstein and SSH types). See :ref:`electronphonon` for the formats.

ModPara file (modpara.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~

This file determines parameters for calculation. An example of the
file format is shown as follows.

::

    --------------------
    Model_Parameters   0
    --------------------
    VMC_Cal_Parameters
    --------------------
    CDataFileHead  zvo
    CParaFileHead  zqp
    --------------------
    NVMCCalMode    0
    NGrandCanonical 0
    NGCInitNelec   -1
    NLanczosMode   0
    NLanczosStep   1
    NLanczosEstimatorMode 0
    NLanczosSupportMode 0
    --------------------
    NDataIdxStart  1
    NDataQtySmp    1
    --------------------
    Nsite          16
    Nelectron      8
    2Sz            0
    NSPGaussLeg    1
    NSPStot        0
    NMPTrans       1
    NSROptItrStep  1200
    NSROptItrSmp   100
    DSROptRedCut   0.001
    DSROptStaDel   0.02
    DSROptStepDt   0.02
    NVMCWarmUp     10
    NVMCInterval   1
    NVMCSample     1000
    NExUpdatePath  0
    RndSeed        11272
    NSplitSize     1
    NStore         1

File format
^^^^^^^^^^^

-  Lines 1 - 5: Header

-  Line 6: [string01] [string02]

-  Line 7: [string03] [string04]

-  Line 8: Header

-  Lines 9 - : [string05] [int01] (or [double01])

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** Set a keyword for header of output files.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** Set a header of output files. For example, the
   output file of one-body green’s functions are named as
   **xxx\_cisajs.dat**, where **xxx** is [ string02 ].

-  [ string03 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** Set a keyword for header of output files for
   variational parameters.

-  [ string04 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** Set a header of output files for variational
   parameters. For example, the output file of optimized variational
   parameters are named as **xxx\_opt.dat**, where **xxx** is
   [ string04 ].

-  [ string05 ]

   **Type :** string-type

   **Description :** Select a word from keywords.

-  [ int01 ] ([double01])

   **Type :** int (double)-type (blank parameter not allowed)

   **Description :** A parameter which is correlated with a keyword.

User rules
^^^^^^^^^^

-  From Line 9: After setting keywords at [string 01], a half-width
   blank is needed for setting a parameter.

-  From Line 9: When the first character of the line is "-", the line is
   not read and skipped.

Keywords and parameters
^^^^^^^^^^^^^^^^^^^^^^^

-  ``NVMCCalMode``

   **Type :** int-type (default value: 0)

   **Description :** [0] Optimization of variational parameters, [1]
   Calculation of one body and two body Green’s functions.

-  ``NGrandCanonical``

   **Type :** int-type (default value: 0)

   **Description :** Set to 1 to sample all even particle-number sectors.
   The grand-canonical pair wave function is

   .. math::

      |\phi_{\rm GC}\rangle = \exp\Big[\sum_{I,J} f_{IJ}\, c_{I}^{\dagger} c_{J}^{\dagger}\Big]|0\rangle,

   where :math:`f_{IJ}` are the ``OrbitalGeneral`` parameters
   (:math:`I=(i,\sigma)`). Its :math:`N`-particle component is the Pfaffian
   of :math:`F_{IJ}=f_{IJ}-f_{JI}` restricted to the occupied orbitals, so the
   canonical component coincides with :math:`|\phi_{\rm pair}\rangle` up to
   normalization. The relative sign between particle-number sectors follows
   this definition; it fixes the sign of the ``AnomalousG`` expectation
   values and of the ``AnomalousTerm`` energy response.

   The orbital input selects one of two pairing forms.

   * General pairing: ``OrbitalGeneral``, or ``OrbitalAntiParallel``
     together with ``OrbitalParallel``. Pair additions and removals change
     :math:`S^z`, so ``2Sz=-1`` is required.
   * Anti-parallel pairing: ``OrbitalAntiParallel`` (or its alias
     ``Orbital``) alone. The wave function

     .. math::

        |\phi_{\rm GC}\rangle = \exp\Big[\sum_{i,j} F_{ij}\,
        c_{i\uparrow}^{\dagger} c_{j\downarrow}^{\dagger}\Big]|0\rangle

     has weight only on configurations with :math:`N_\uparrow=N_\downarrow`,
     and ``2Sz=0`` must be given explicitly (the default ``-1`` and other
     values are rejected). In this mode, the ``2Sz`` line must contain one
     complete base-10 integer in the C ``int`` range; decimal notation such
     as ``0.0``, nonfinite values, trailing tokens, and truncated lines are
     rejected before conversion. :math:`F_{ij}` is the anti-parallel parameter
     itself, including the sign column. The same state written as
     ``OrbitalGeneral`` uses :math:`F_{ij}/2` for the up-down pairs and 0 for
     the same-spin pairs, because :math:`F_{IJ}=f_{IJ}-f_{JI}` counts each
     pair twice; equal numbers in the two formats are different states.
     The sampler keeps :math:`N_\uparrow=N_\downarrow` by adding or removing
     one up-down pair and by hopping electrons without changing their spin.
     Anti-parallel pairing alone is not a spin (:math:`S=0`) projection;
     ``NSPGaussLeg>=2`` with ``NSPStot=0`` adds one (see below).
     Every Hamiltonian term must conserve :math:`S^z` as a whole: ``Trans``
     must not flip a spin, an ``InterAll`` or ``NBodyInterAll`` term may
     contain spin-flip factors only when
     :math:`\sum(\sigma_{\rm out}-\sigma_{\rm in})=0` over the term, and
     ``AnomalousTerm`` pairs must be up-down. Terms that would cancel only
     after summing several rows are not simplified, and rows with a zero
     coefficient are exempt from the rule but still checked for indices.
     Measurement inputs (``OneBodyG``, ``TwoBodyG``, ``NBodyG``,
     ``AnomalousG``) are not restricted; operators that change :math:`S^z`
     have zero expectation value. :math:`\langle H^2\rangle` is the sample
     average of :math:`|E_{\rm loc}|^2`; it equals
     :math:`\langle\phi|H^2|\phi\rangle/\langle\phi|\phi\rangle` when the
     wave function has no zero amplitude inside the
     :math:`N_\uparrow=N_\downarrow` sector, while for a state with such nodes
     the part of :math:`H|\phi\rangle` on the nodes is missed.

   In both forms the uniform rescaling of the pair parameters used in
   canonical runs is not applied, because it would change the relative
   weights of particle-number sectors. Both forms require complex
   variational parameters, ``NExUpdatePath=0``,
   a nonzero ``NMPTrans`` with ``abs(NMPTrans) <= NQPTrans``, and
   ``NQPOptTrans<=1``. General pairing requires ``NSPGaussLeg=1``;
   anti-parallel pairing also accepts the spin projection described below.
   RBM, BackFlow, OptTrans, UpdateWeight, local
   spins, and SR-CG are not supported. Lanczos is supported only as the
   first-step stabilized estimator (see ``NLanczosEstimatorMode``).

   Each quantum-projection component is kept either with its inverse matrix or,
   when its Pfaffian is zero or the factorization is classified singular or
   near-singular by the scale-aware tests of the absolute Pfaffian backend, as a
   Pfaffian-only component whose candidate amplitudes and parameter derivatives
   are evaluated directly (full Pfaffian and cofactor expansion). The run
   stops on nonfinite values, invalid arguments, or factorization or workspace
   failures. The Pfaffian routines also stop if they detect ``__FAST_MATH__``.
   Fast-math optimizations can discard compensation terms in projected sums
   and remove checks for NaN and infinity. CMake applies the following options
   to C sources in ``vmc.out`` and its tests. Other toolchains require
   equivalent options even if they do not define ``__FAST_MATH__``.

   - GNU and Clang variants use ``-fno-fast-math -ffp-contract=off``.
   - Intel classic (icc) uses ``-fp-model precise -no-fma``.
   - Intel LLVM (icx) uses ``-fp-model=precise -ffp-contract=off``.

   At the end of a run one line
   ``GC component stats: ...`` reports how often each path was used. A
   measurement sample that cannot be evaluated now stops every rank instead
   of being skipped, and an initial configuration whose projected amplitude
   is zero is reported with a request to change ``NGCInitNelec`` or to check
   the ``TransSym`` weights. Acceptance is decided in the log domain for both
   pairing forms, so a finite but large amplitude ratio is accepted rather
   than rejected by an overflowing weight.

   Momentum projection uses the first ``abs(NMPTrans)`` patterns of
   ``TransSym`` with their complex weights, as in canonical runs: for a
   translation by :math:`R` the weight :math:`e^{-iKR}/N_{\rm T}` selects
   the total momentum :math:`K`. Because the component for a translation
   :math:`R` evaluates the pair function at the translated sites, the
   projected state satisfies
   :math:`\hat T_1|\Psi_K\rangle=e^{-iK}|\Psi_K\rangle`.
   A pair function that is not translation invariant
   makes the projection nontrivial. Configurations whose translated
   components vanish are handled as Pfaffian-only components (a direct
   Pfaffian per candidate), which is correct but slower than the inverse
   update. :math:`\langle H^2\rangle` in ``zvo_out`` remains the sample
   average of :math:`|E_{\rm loc}|^2` over configurations with nonzero
   amplitude. Thus, with pair-creation terms and an exact node such as the
   :math:`K\ne0` vacuum, it is smaller than
   :math:`\|H\Psi\|^2/\|\Psi\|^2` by the nodal contribution.

   If the sum of the parsed ``TransSym`` weights is exactly zero, the vacuum
   and fully occupied configurations have exactly zero projected amplitude.
   This applies both to momentum projection alone (``NSPGaussLeg=1``) and
   to combined spin/momentum projection. Choose an even particle number
   with ``0 < NGCInitNelec < 2*Nsite`` in that case; starting at either
   forbidden boundary produces an explicit error after one attempt.
   Small nonzero weight sums are not treated as zero. This exact-zero
   guarantee does not extend to cancellation nodes at intermediate particle
   numbers. It does not change the finite-quadrature weights or renormalize
   particle-number sectors.

   With anti-parallel pairing, ``NSPGaussLeg=G>=2`` and ``NSPStot=0``
   project the trial state onto total spin :math:`S=0` with the
   Gauss-Legendre quadrature in :math:`\beta\in[0,\pi]` used in canonical
   runs:

   .. math::

      \Psi(x)=P_{\rm ch}(x)\sum_{g=1}^{G}a_g\,
      {\rm Pf}\big[A(\beta_g)\big|_x\big],\qquad
      a_g=\tfrac12\sin\beta_g\,w_g,

   where :math:`A(\beta)` is the pair matrix rotated by
   :math:`e^{-i\beta S^y}`, :math:`x` runs over the
   :math:`N_\uparrow=N_\downarrow` configurations of every even particle
   number, and :math:`P_{\rm ch}` collects the spin-scalar correlation
   factors such as Gutzwiller and Jastrow. ``NSPGaussLeg=1`` omits the
   spin projection (:math:`\beta=0`, weight 1). The same weights are used
   in all particle-number sectors: the vacuum amplitude is
   :math:`\sum_g a_g`, which tends to 1 only for large :math:`G`, and the
   sectors are not renormalized separately. A finite :math:`G` approximates
   the exact projection; no minimum number of points is imposed, so check
   convergence by increasing ``NSPGaussLeg``. In GC mode ``NSPGaussLeg`` and
   ``NSPStot`` must be single base-10 integers in the C ``int`` range, as
   for ``2Sz``. Spin and momentum projection can be combined: for
   :math:`R=|\mathrm{NMPTrans}|` translations with input weights :math:`w_r`,
   the sum becomes :math:`\sum_{r,g}w_r a_g\,{\rm Pf}[A_r(\beta_g)|_x]`.
   This supports both periodic and antiperiodic boundary conditions with the
   corresponding signed ``TransSym`` rows. The workspace requires
   :math:`2GR+5G` to fit in a C ``int``; oversized input is rejected before
   allocation. ``SpinJastrow`` is rejected for ``NSPGaussLeg>=2`` because
   :math:`\exp(\sum_{ij}v_{ij}m_im_j)` is not a spin scalar and would break
   a fixed total spin. General pairing is not supported with spin projection.
   Ordinary GC also supports integer ``NSPStot=S>0`` as described below.
   The existing prohibition on ``OptTrans`` in
   GC mode also remains in effect.

   **Finite total spin without Lanczos.** With anti-parallel pairing,
   ``2Sz=0`` and ``NSPGaussLeg>=2``, ordinary measurement and dense-SR
   optimization accept ``0 <= NSPStot <= Nsite/2`` (integer division).
   ``NSPStot`` is :math:`S`, not :math:`2S` or :math:`S^z`.
   For :math:`S>0` the quadrature weights are
   :math:`a_g(S)=\frac12\sin\beta_g\,w_g P_S(\cos\beta_g)`, where
   :math:`P_S` in this weight denotes the Legendre polynomial. In the
   converged limit the raw pair state tends to
   :math:`\mathcal{P}_S|\phi\rangle/(2S+1)`, where
   :math:`\mathcal{P}_S^2=\mathcal{P}_S` is the total-spin projector.
   This common factor does not change relative particle-number weights.
   ``NSPGaussLeg=1`` still omits spin projection and does not activate
   finite-S behavior. Finite-S projection can be combined with momentum
   projection and PBC/APBC. The first-step stabilized Lanczos estimator
   also supports finite S; see ``NLanczosEstimatorMode`` below.

   A configuration needs at least :math:`2S` singly occupied sites;
   therefore only :math:`2S\le N\le2N_{\rm site}-2S` can contribute.
   Configurations that violate this condition are exact zeros, including
   at finite quadrature order. This mask is part of the finite-G state,
   not merely a rounding correction. For exactly antisymmetric pair
   functions, :math:`N/2-S` must also be even. An exactly symmetric pair
   function has no :math:`S>0` component and is rejected. These symmetry
   tests use the actual signed pair parameters without a tolerance;
   small nonzero amplitudes are not discarded. A zero at a symmetric
   parameter point can still have a nonzero symmetry-breaking derivative.

   **SR at parameter-dependent nodes.** The ordinary SR estimator samples
   only configurations with nonzero wave-function amplitude. It can omit
   energy-gradient and overlap-matrix contributions when a zero amplitude
   has a nonzero parameter derivative. In particular, an exactly pure
   triplet starting state is outside the validated scope of unconstrained
   SR; with a particle-number-changing Hamiltonian even the energy
   gradient can be wrong. This limitation also exists for S=0.
   The code does not automatically detect all such nodes. Use generic
   anti-parallel pair parameters with both singlet and triplet components
   for unconstrained SR, and check sampling and initialization dependence.
   Adding an arbitrarily tiny perturbation does not ensure adequate
   sampling. Fixed-parameter measurement of a pure triplet state remains
   supported. The energy-squared output averages :math:`|E_{\rm local}|^2`
   on nonzero support and omits :math:`H\Psi` contributions on nodes.

   An explicit ``NGCInitNelec`` must permit the requested spin and pair
   symmetry. An omitted value (or ``-1``) selects the nearest permitted
   even number to the usual default, preferring the smaller one on a tie.
   Initialization constructs configurations with enough single occupancy
   and tries at most 100 candidates per permitted number. After an SR
   update makes the saved configuration zero, the sampler reinitializes
   and performs the full warm-up. Finite-S proposals use a uniform balanced
   configuration with probability 1/64, two-pair addition/removal with
   probability 1/8 each, an up-only/down-only spin swap with probability
   1/8, and the original local moves with probability 39/64. Unavailable
   moves are self-loops. The swap enables sampling at maximal spin,
   where particle number is fixed and ordinary hops can all be forbidden.

   Check convergence with increasing ``NSPGaussLeg``, particle-number
   histograms, independent seeds and initial configurations. Agreement of
   :math:`\langle S^2\rangle` with :math:`S(S+1)` alone is not sufficient
   to exclude other-spin contamination; a small-system reference can
   check :math:`\|(S^2-S(S+1))\Psi\|/\|\Psi\|` and other-spin weights.
   General cancellation zeros and slow mixing are not automatically
   resolved by the structural masks. Examples with :math:`S=1` and
   multi-number :math:`S=2` are in ``samples/GrandCanonical/FiniteSpin``.

   If the actual unrotated pair function is exactly antisymmetric
   (:math:`F^T=-F`, pure triplet pairs), the :math:`S=0` projection removes
   every sector with :math:`N=2\pmod 4`. The code checks the parameter values
   including orbital signs at every update, and treats these sectors as exact
   zeros after checking the QP sum for nonfinite values. This also removes
   roundoff residues of the paired quadrature points at finite :math:`G`.
   It applies to momentum projection as well, but not to ``NSPGaussLeg=1``.
   ``NGCInitNelec`` must then be a multiple of four with nonzero projected
   amplitude. If an optimization update invalidates the saved particle number,
   the chain is initialized in a permitted sector and warmed up again.
   Near-antisymmetric functions are not rounded to this symmetry.

   For ordinary GC sampling with active S=0 spin projection, the move mixture now
   includes simultaneous addition/removal of two up-down pairs (probability
   1/8 each) and a uniform balanced configuration (1/64). The remaining 47/64
   uses the original local moves. Each proposal uses its own Metropolis ratio;
   an unavailable move is a self-loop. These moves connect sectors across the
   forbidden intermediate particle number. Older versions using only
   :math:`N\mathbin{\pm}2` could silently stay at the initial particle number.
   Random sequences in this sampling mode have changed. Check particle-number
   histograms, autocorrelation and dependence on the initial configuration;
   global proposals guarantee access to the support, not rapid mixing.

   This mixture applies to every supported anti-parallel pair function with
   active :math:`S=0` projection (``NSPGaussLeg>=2``), including functions
   that are not exactly antisymmetric. It does not enable ``OrbitalGeneral``
   with spin projection. The two-pair and uniform proposals together are
   selected with probability 17/64. Whenever a candidate can be drawn, its
   Pfaffian is evaluated directly at every quadrature/translation point;
   an accepted candidate also rebuilds the matrices. The direct evaluation
   costs :math:`O(N^3)` per point for a candidate with :math:`N` electrons,
   instead of a low-rank update. This can increase the cost per sampling
   step, including for pair functions without the exact triplet symmetry.
   Large-system performance has not been measured; assess both runtime and
   particle-number mixing for the intended system. The proposal mixture and
   random sequences for ``NSPGaussLeg=1`` and canonical sampling are unchanged.

   The Hamiltonian needs to conserve only :math:`S^z`; it does not have to be
   :math:`SU(2)` symmetric. Each measured operator whose total :math:`S^z`
   change is nonzero has zero expectation value, while a product whose
   factors flip spins but conserve :math:`S^z` as a whole, such as
   :math:`S^+_iS^-_j`, is evaluated. :math:`\langle\mathbf S^2\rangle` is
   obtained from the outputs as
   :math:`\langle S_z^2\rangle+\tfrac12\sum_{ij}\langle
   S^+_iS^-_j+S^-_iS^+_j\rangle` with the ``TwoBodyG`` rows
   ``i 0 i 1 j 1 j 0`` and ``i 1 i 0 j 0 j 1`` and the
   :math:`\langle S_z^2\rangle` column of ``zvo_out``. Without
   :math:`SU(2)` symmetry :math:`H\Psi` can leave the support of
   :math:`\Psi`, and :math:`\langle H^2\rangle` is the support average
   described above. The finite-:math:`G` wave function is checked against
   an independent Fock-space oracle, and its convergence to the exact
   :math:`S=0` projection is checked on a four-site ring. An example with a
   generator script is in ``samples/GrandCanonical/SpinProjection``.

   A negative ``NMPTrans`` selects the boundary-sign columns in the orbital
   input, while its absolute value selects the number of ``TransSym``
   patterns. It does not modify the Hamiltonian, so keep the following
   inputs consistent for anti-periodic boundary conditions (APBC).

   * The Hamiltonian (``Trans`` etc.): coefficients that cross an
     anti-periodic boundary carry the boundary phase :math:`-1` (for a
     chain, :math:`c_{L}=-c_{0}` flips the sign of the boundary bond).
   * ``OrbitalGeneral``: the sixth column gives the sign that multiplies
     :math:`F_{IJ}` (:math:`F_{IJ}=s_{IJ}f_{k}-s_{JI}f_{k}` with
     :math:`s_{JI}=-s_{IJ}`).
   * ``OrbitalAntiParallel`` / ``Orbital`` (anti-parallel pairing): the
     fourth column of every pair row is the sign :math:`\pm1` that
     multiplies :math:`F_{ij}`.
   * ``TransSym``: its site mappings include the boundary signs. The identity
     pattern has sign +1 on every site; APBC does not require a negative sign
     on that pattern.

   With ``2Sz=-1`` and ``phase0=180`` or similar settings, StdFace writes a
   ``Trans`` file that includes the boundary phases and an
   ``orbitalidxgen.def`` with one variational parameter and one boundary
   sign per pair. To use them, keep only ``OrbitalGeneral`` as the orbital
   entry of ``namelist.def`` (remove the ``Orbital`` and ``OrbitalParallel``
   lines and enable the commented ``OrbitalGeneral`` line) and set
   ``NGrandCanonical=1``, ``2Sz=-1``, ``NExUpdatePath=0``,
   ``NSPGaussLeg=1``, and ``NMPTrans=-1`` in ``modpara.def`` without an
   ``OptTrans`` file (do not keep the ``NSPGaussLeg=8`` that StdFace writes
   when ``2Sz`` is omitted). ``Ncond`` does not constrain the particle number
   in GC mode, so give ``NGCInitNelec`` and explicit complex initial
   parameters. StdFace uses ``NMPTrans=-1`` by default also for periodic
   inputs, so that value alone does not indicate a physical APBC. General
   twist angles and BackFlow are not supported. A four-site identity-only
   example and its conversion script are in
   ``samples/GrandCanonical/APBC_chain``; a multi-translation example is in
   ``samples/GrandCanonical/MomentumProjection``.

   For anti-parallel pairing, run StdFace with ``2Sz=0``, ``phase0=180`` (or
   similar), and ``ComplexType=1``. It writes the boundary phases into
   ``Trans`` and a four-column ``orbitalidx.def`` (pair table with one sign
   per row) referenced by the ``Orbital`` entry. Keep ``Orbital`` (or rename
   it to ``OrbitalAntiParallel``) as the only orbital entry of
   ``namelist.def`` with no ``OrbitalGeneral`` or ``OrbitalParallel`` line,
   and set ``NGrandCanonical=1``, ``2Sz=0``, ``NExUpdatePath=0``, and
   ``NMPTrans=-1`` in ``modpara.def`` without an ``OptTrans`` file. Keep the
   ``NSPGaussLeg=8`` and ``NSPStot=0`` that StdFace writes for ``2Sz=0`` to
   apply the :math:`S=0` projection, or set ``NSPGaussLeg=1`` for the
   unprojected state. Keep the boundary
   phases in ``Trans`` and the identity first ``TransSym`` pattern, check
   that the orbital header has ``ComplexType 1``, and give ``NGCInitNelec``
   and complex initial parameters. Do not apply the ``OrbitalGeneral``
   :math:`F/2` conversion to the anti-parallel table. A four-site
   anti-parallel input is in ``samples/GrandCanonical/AntiParallel``.

-  ``NGCInitNelec``

   **Type :** int-type (default value: -1)

   **Description :** Initial particle-number hint for grand-canonical
   sampling. ``-1`` selects the built-in initialization; an explicitly given
   odd value is rounded down to the nearest even value.

-  ``NLanczosMode``

   **Type :** int-type (default value: 0)

   **Description :** [0] Not using single Lanczos step, [1] Calculating
   energy by using Single Lanczos Step, [2] Calculating one body and two
   body Green’s functions by using Single Lanczos Step (Condition: The
   options 1 and 2 can be selected when ``NVMCCalMode`` = 1).

   With ``OrbitalGeneral`` / FSZ or BackFlow, only
   ``NLanczosMode=1`` is supported. In these cases the Hamiltonian is
   limited to ``Transfer`` and diagonal number-operator interactions
   (``CoulombIntra``, ``CoulombInter``, and ``Hund``).
   ``NLanczosMode=2`` and Lanczos corrections for ``NBodyG`` /
   ``NBodyInterAll`` are not supported.

-  ``NLanczosStep``

   **Type :** int-type (default value: 1)

   **Description :** Selects the order of the power-Lanczos calculation.
   [1] keeps the legacy single-step calculation and output unchanged.
   [2] optimizes a wave function
   :math:`(c_0+c_1\hat{H}+c_2\hat{H}^2)|\psi\rangle` in the
   three-dimensional Krylov subspace.

   The second step requires ``NVMCCalMode=1`` and ``NLanczosMode=1``.
   It supports two model classes with real or complex non-FSZ pair
   orbitals:

   * The electronic class uses ``NExUpdatePath=0`` and supports
     spin-conserving ``Transfer`` terms
     (:math:`\sigma_1=\sigma_2`) and diagonal number-operator
     interactions (``CoulombIntra``, ``CoulombInter``, and ``Hund``).
     Existing spin and momentum projections are supported.
   * The pure spin-1/2 class uses ``NExUpdatePath=2`` and requires
     ``NLocalSpin=Nsite=2*Ne``, ``NTransfer=0``, and ``NQPFull=1``.
     Its Hamiltonian may contain diagonal number-operator interactions
     and ``Exchange`` terms. This covers Heisenberg/XXZ, nonuniform,
     and Ising-limit inputs in the fixed ``2Sz=0`` sector.

   ``OrbitalGeneral`` / FSZ, BackFlow, RBM, ``PairHop``, ``InterAll``,
   ``NBodyInterAll``, and ``NBodyG`` are rejected before sampling.
   ``reweight=1`` is also rejected for the second step: it changes weights
   only on the base-wave-function support and cannot recover configurations
   having zero base amplitude.
   ``Exchange`` remains unsupported in the electronic class, and
   ``Transfer`` remains unsupported in the pure-spin class. Mixed
   localized/itinerant models and pure-spin quantum projection with
   ``NQPFull>1`` are also outside the current scope. Second-step Green's
   functions are not calculated.
   The Gutzwiller ``ProjRatio`` path is checked against an independent
   ED oracle. A nontrivial :math:`k=\pi` momentum projection is checked
   against independent real and complex projected-ED value oracles.
   The real oracle covers serial, MPI, and OpenMP paths; the complex
   oracle currently covers the serial path. For the second-step Lanczos
   path, nontrivial spin projection has runtime and structural smoke
   coverage, but not an independent projected-ED value oracle.

   In the electronic class with ``NQPFull=1``, the :math:`H^3` local
   power is evaluated by nested
   outer and inner loops over ``Transfer`` terms, so its dominant operator
   count grows as :math:`O(N_{\mathrm{Transfer}}^2)`.  With a nontrivial
   quantum projection (``NQPFull>1``), the direct-contraction path for
   projected :math:`H\,CACA` matrix elements adds another ``Transfer``
   loop.  Its dominant operator count is therefore
   :math:`O(N_{\mathrm{Transfer}}^3)`, and its ``GreenFuncN`` work is
   proportional to ``NQPFull``.

   In the pure-spin class, each ``Exchange`` bond is expanded into its
   two oriented spin-exchange operators. The direct :math:`H^3`
   contraction evaluates active paths of depth one, two, and three with
   ``GreenFuncN`` orders 2, 4, and 6. If :math:`A` oriented exchanges
   are active for a sample, the corresponding call-count bounds are
   :math:`A`, :math:`A^2`, and :math:`A^3`; the depth-three term
   dominates. Only ``NQPFull=1`` is currently supported for this class.

   Projection can consequently increase second-step measurement time
   substantially. Benchmark a small instance with the same
   ``NSPGaussLeg`` and ``NMPTrans`` intended for the production run, and
   use a baseline from the target Linux/HPC environment for performance
   decisions. The manual, non-CI source-tree probe
   ``test/python/lanczos2_cost_probe.py`` accepts ``--nspgaussleg`` and
   ``--nmptrans`` grids and records ``NQPFull``, Timer 41, and Timer 95 in
   its JSON output.

   A non-finite local power or moment, an invalid overlap matrix, a
   failed generalized eigensolve, or an output error terminates the run
   with a diagnostic. The
   ``MVMC_LANCZOS2_TEST_NONFINITE_SAMPLE`` environment variable used
   to test this failure path is test-only: it is compiled into
   ``Testing=ON`` builds and is absent from normal ``Testing=OFF``
   builds. If the overlap matrix is not positive definite,
   the solver retries once with a relative diagonal regularization of
   :math:`10^{-12}` and records this in ``solve_flag``.

-  ``NLanczosEstimatorMode``

   **Type :** int-type (default value: 0)

   **Description :** [0] uses the legacy Power-Lanczos calculation. [1]
   explicitly enables the numerically stabilized energy/variance estimator
   in expert mode. It requires ``NVMCCalMode=1``, ``NLanczosMode=1``, and
   ``NLanczosStep=1`` or ``2``. Independent chains determine the coefficients
   and estimate the final energy. In canonical runs FSZ, BackFlow, RBM,
   reweighting, and Green's functions are outside this mode; grand-canonical
   runs are described below. Its only result file is
   ``xxx_pl_out_yyy.dat``. ``NVMCSample`` must be at least 8 and divisible by
   a block count between 4 and 16 with at least two samples per block; a
   multiple of 16 is recommended.

   In canonical runs using the Hamiltonian as the Lanczos operator
   (no ``LsTrans`` or ``LsInterAll``), the following restrictions apply
   at both steps. The electronic model allows only spin-conserving ``Trans``
   terms and does not support ``Exchange``. The pure-spin model allows
   ``Exchange`` and requires zero ``Trans`` terms. Both models exclude
   ``PairHop``, ``InterAll``, ``NBodyInterAll``, and ``NBodyG``.

   In this estimator mode, each inner MPI group defined by ``NSplitSize`` runs
   one independent coefficient chain and one independent final chain. MPI
   ranks within a group cooperate in the quantum-projection amplitude
   evaluation. ``NVMCSample`` is the length of each chain, and the number of
   chains is the number of inner groups (normally
   ``ceil(MPI_size/NSplitSize)``). Thus each stage contributes
   ``NVMCSample * number_of_chains`` samples. Coefficient matrices are summed
   over all chains before one common generalized eigenproblem is solved; the
   final-chain statistics are then summed over all chains using those common
   coefficients. With ``NSplitSize=1``, every MPI rank runs an independent
   chain. Increasing ``NSplitSize`` trades sample parallelism for parallel
   quantum-projection evaluation; ranks beyond ``NQPFull`` in a group have
   empty local projection ranges.

   Supplying ``LsTrans`` or ``LsInterAll`` selects the independent-operator
   route with basis :math:`\{\Psi,H'\Psi\}`. This route additionally requires
   real variational parameters, ``NLanczosStep=1``, ``NExUpdatePath=0``, and
   physical mode. The physical :math:`H` and independent :math:`H'` may
   contain only ``Trans`` and ``InterAll`` rows. FSZ, BackFlow, RBM,
   reweighting, native model couplings, special updates, and Green's-function
   measurements are rejected. ``NQPFull`` remains a run-time value and is not
   fixed by this feature.

   With ``NGrandCanonical=1``, build with ``PFAFFIAN_BLOCKED=OFF``
   (the default). The estimator requires ``NLanczosMode=1``,
   ``NLanczosStep=1``, ``NLanczosEstimatorMode=1``,
   ``NVMCCalMode=1``, ``NExUpdatePath=0``, and ``reweight=0``. Any other
   Lanczos setting, including the legacy estimator, is rejected when the input
   is read. The corrected state is
   :math:`|\Phi\rangle=(c_0+c_1\hat H)|\Psi_{\rm GC}\rangle` with one
   pair of coefficients for all particle numbers; particle-number sectors are
   neither projected again nor normalized separately. Both pairing forms of
   ``NGrandCanonical`` are supported with complex parameters, the correlation
   factors, and the projections of grand-canonical runs (spin and momentum
   projection for anti-parallel pairing, momentum projection for general
   pairing). The Hamiltonian may contain only spin-conserving, Hermitian
   ``Trans`` rows, ``CoulombIntra``, ``CoulombInter``, and ``Hund``.
   ``PairHop``, ``Exchange``, ``InterAll``, ``NBodyInterAll``,
   ``AnomalousTerm``, ``LsTrans``/``LsInterAll``, ``Twist``, and the features
   excluded for ``NGrandCanonical`` are rejected. The energy is the
   expectation value of this :math:`H`, including any :math:`-\mu N` written
   in ``Trans``. Final-state number moments and the histogram are written
   separately to ``zvo_gc_pl_number_001.dat``; ``zvo_gc.dat`` is not written.
   Canonical runs accept ``OneBodyG`` and ``TwoBodyG`` entries
   in this mode without evaluating them, whereas a grand-canonical run
   rejects ``OneBodyG``, ``TwoBodyG``, ``TwoBodyGEx``, ``NBodyG``, and
   ``AnomalousG`` files that contain at least one element, so that requested
   output is never silently missing. Files with zero elements are accepted.

   **Finite S with the first Lanczos step.** Anti-parallel pairing with
   ``2Sz=0``, ``NSPGaussLeg>=2``, and integer
   ``0 < NSPStot <= Nsite/2`` is supported, including scalar Gutzwiller/Jastrow
   factors, momentum projection, and PBC/APBC. The structural selection
   rules under ``NGrandCanonical`` apply to the base state :math:`\Psi`,
   not to :math:`H\Psi` or the final state :math:`\Phi`. In particular,
   a base-state node may have nonzero final weight. The Hamiltonian need
   only conserve :math:`S^z`; the program does not require or check
   :math:`[H,S^2]=0`. A vanishing commutator guarantees that applying H
   preserves an exactly spin-projected state. Finite quadrature defines a
   finite-G approximation even then; increasing arithmetic precision does
   not remove its quadrature error. Check convergence in ``NSPGaussLeg``.
   The finite-S proposal mixture is 1/16 uniform balanced configuration,
   8/16 two-pair flips, 2/16 single-spin site swaps, and 5/16 local moves.
   Unavailable moves are self-loops; each component is symmetric. These
   choices apply to both coefficient and final sampling. Initial N is
   selected within the base-state support, while final proposals can leave
   it. An explicit ``NGCInitNelec`` must satisfy the base selection rules.
   A complete S=2, N=4/6 input is in
   ``samples/GrandCanonical/FiniteSpin/FirstLanczos``.

   The sample-count rule above is applied twice: to ``NVMCSample`` of each
   chain and to the total ``NVMCSample * number_of_chains`` of each stage.
   For example, ``NVMCSample=9`` is rejected even with two chains; multiples
   of 16 satisfy both. Outside finite-S mode, configurations are proposed by symmetric moves that
   change the particle number (local moves with probability 15/16 and a
   uniform draw over all allowed configurations with probability 1/16), and
   the transition rule does not depend on whether an amplitude is zero.
   For the exactly antisymmetric pair function with active :math:`S=0`
   projection, sectors :math:`N=2\pmod4` are classified as exact zeros after
   checking component failures. The local mixture is then 8/16 two-pair
   flips (:math:`N\mathbin{\pm}4`) and 7/16 of the preceding local kernel;
   the uniform component remains 1/16. Two sites of each spin are chosen
   uniformly without replacement from all sites; the four occupations are
   flipped only if they agree, and otherwise the proposal is a self-loop.
   This keeps forward and reverse proposal probabilities equal. The symmetry
   proof is frozen with the parameter generation; near-antisymmetric inputs
   are not rounded to exact zeros. ``NGCInitNelec`` must be a multiple of four
   for this symmetry (see ``NGrandCanonical``).

   For S=0, the two-pair moves in GC Lanczos are enabled only for this exact
   symmetry. Near-antisymmetric S=0 pair functions retain the 15/16 local and
   1/16 uniform mixture to preserve existing random sequences. In such cases,
   the small weight of intermediate particle-number sectors can suppress local
   transitions, and the uniform proposals can have low acceptance. Slow
   particle-number mixing therefore remains possible. Ordinary GC sampling
   with active spin projection includes two-pair moves even for these inputs,
   as described under ``NGrandCanonical``. For GC Lanczos, compare independent
   seeds and different allowed initial particle numbers, and check convergence
   with longer warm-up and sampling runs before relying on reported errors.
   Access to all allowed configurations does not guarantee rapid mixing.

   Only the first configuration of the final chain is redrawn, at most 1024
   times, when :math:`\Phi` is exactly or numerically zero or its local
   energy cannot be formed; the attempts are reported on standard output as
   ``GC Lanczos bootstrap: ...``. After that, an unresolved floating-point
   acceptance decision or local energy uses the optional GMP/MPFR backend
   when available. Configure with ``-DMVMC_GC_REFINEMENT=ON`` to require its
   development libraries, ``AUTO`` (default) to enable it when found, or
   ``OFF`` to disable it. Refinement imports the already formed binary64
   matrices, weights and coefficients exactly, and uses the same proposal
   and uniform random value. It neither changes the finite-G state nor
   substitutes a new random draw. Exact-zero candidates are rejected.

   **The supplied finite-S first-Lanczos sample requires an enabled
   refinement backend to run.** Use ``-DMVMC_GC_REFINEMENT=ON`` and check
   for ``GC exact-input refinement enabled (MPFR/GMP)`` in the CMake output.
   ``AUTO`` without GMP/MPFR leaves the backend disabled. With that build
   or ``OFF``, the S=2, G=16 sample above accepts the input but stops in
   final warm-up with ``numeric_zero``; this was observed with the supplied
   seed and all eight alternative seeds checked.

   Finite-S final sampling can frequently propose configurations where
   :math:`\Phi` vanishes. For example, if H conserves N, both :math:`H\Psi` and
   :math:`\Phi` vanish outside the particle-number support of :math:`\Psi`. Ordinary
   binary64 evaluation need not certify those zeros, so backend-free runs
   cannot be relied on to complete. The supplied sample invoked refinement
   9088 times, including 4882 exact-zero outcomes, in a validation run;
   refinement can be a substantial part of the computational cost.
   Another example is momentum projection with :math:`K\ne0`: vacuum and
   fully occupied amplitudes can be numerical zeros when ``TransSym``
   weights do not sum to exactly zero, stopping a backend-free run when
   proposed (see ``NGrandCanonical``).

   Without the backend, an unresolved final decision stops the run;
   finite-S input is not rejected at input validation solely for its absence.
   With it, unresolved precision, nonfinite input or resource exhaustion
   still stops the run without publishing a result. Refinement is bounded
   (16384 entries per Pfaffian matrix, 8192 cache entries and expression terms,
   65536 rational bits, 2000000 node calls, MPFR precision up to 4096 bits);
   large inputs are not guaranteed to fit these limits. Failures report
   ``GC Lanczos refinement failed: ...`` when applicable and
   ``GC Lanczos failure: stage=... chain=... N=... status=...
   amplitude_state=...`` to standard error. A node-rich input can therefore
   stop even when ordinary GC sampling completes, especially with the
   backend disabled. Inspect the reported status instead of treating a
   stopped run as a zero-energy measurement.
   Standard output also prints
   ``GC Lanczos energy check: E_coeff=... E_final=...``, which compares the
   energy of the coefficient chain with the final energy.
   :math:`E_{\rm coeff}` is selected from the same samples as the
   coefficients and is not a pass/fail criterion. An example is in
   ``samples/GrandCanonical/FirstLanczos``.

-  ``NLanczosSupportMode``

   **Type :** int-type (default value: 0)

   **Description :** Controls the independent power-Lanczos support audit.
   [0] is strict production mode. It stops before the Lanczos solver when
   ``M02`` and ``M11`` disagree, when (for the second step) ``M03`` and
   ``M12`` disagree, or when fewer than 32 valid samples make the audit
   inconclusive, or when a relative difference of at least 0.5 remains below
   the 4.5-score mismatch threshold and is therefore unresolved. Samples
   with an exactly zero reweighting weight are omitted from the valid count.
   [1] is an explicit experimental compatibility mode. It
   continues through the legacy support-restricted estimator and marks a
   failed audit as ``biased-diagnostic-only`` in
   ``xxx_ls_support_yyy.dat``. A passing audit is necessary but not
   sufficient to prove complete support at every higher Krylov order.

-  ``DLanczosGuideEps``

   **Type :** double (default value: 0.0)

   **Description :** Experimental. In the legacy Power-Lanczos calculation
   (``NVMCCalMode=1``, ``NLanczosMode=1``, ``NLanczosStep=1``, and
   ``NLanczosEstimatorMode=0``), this replaces the sampling weight by
   :math:`q_\varepsilon(x)=|J(x)|^2\max(P(x)^2,\varepsilon A(x)^2)`, where
   :math:`P=\sum_q a_q` is the quantum-number-projected sum and
   :math:`A=\sum_q |a_q|`. With 0, the sampler uses :math:`|\psi|^2` as
   before. With a positive value, the acceptance ratio uses
   :math:`q_\varepsilon` and each measured sample carries the weight
   :math:`|\psi|^2/q_\varepsilon=P^2/\max(P^2,\varepsilon A^2)`.
   This is allowed only with real variational parameters and without
   BackFlow, RBM, reweighting, or grand-canonical sampling. Samples with
   :math:`P=0` remain in the guide-distribution visit count, carry zero
   weight, and are excluded before evaluating local quantities. They are
   counted in ``xxx_nzguide_yyy.dat``. A bin with a nonzero exact-zero or
   numerical-skip count cannot be used for Lanczos moments. No recommended
   value of :math:`\varepsilon` is given.

-  ``NDataIdxStart``

   **Type :** int-type (default value: 0)

   **Description :** An integer for numbering of output files. For
   ``NVMCCalMode`` = 0 , ``NDataIdxStart`` is added at the end of the
   output files. For ``NVMCCalMode`` = 1, the files are outputted with
   the number from ``NDataIdxStart`` to
   ``NDataIdxStart`` + ``NDataQtySmp``-1.

-  ``NDataQtySmp``

   **Type :** int-type (default value: 1)

   **Description :** The set number for outputted files (only used for
   ``NVMCCalMode`` = 1).

-  ``Nsite``

   **Type :** int-type (Positive integer)

   **Description :** The number of sites.

-  ``Nelectron``

   **Type :** int-type (Positive integer)

   **Description :** The number of electron pairs (the electron number
   is given by 2 ``Nelectron``). For canonical calculations
   (``NGrandCanonical=0``) ``Nelectron`` (or the value derived from
   ``Ncond``) must be at least 1; ``Nelectron <= 0`` is rejected as an
   input error.

-  ``Ncond``

   **Type :** int-type (greater than or equal to 0)

   **Description :** The number of conduction electrons. Electrons of
   localized spins are not counted, so that ``Ncond`` is 0 for a pure
   spin system. ``Ncond`` must not exceed
   2 (``Nsite`` - ``NlocalSpin``). When ``NGrandCanonical=0``, the sum
   ``NlocalSpin`` + ``Ncond`` must be even and at least 2 (one electron pair).

-  ``2Sz``

   **Type :** int-type

   **Description :** The value of :math:`2S_z`. Since the electrons form
   pair, :math:`2S_z` must be even number.

-  ``NSPGaussLeg``

   **Type :** int-type (Positive integer, default value: 8)

   **Description :** The mesh number for the Gauss-legendre quadrature
   about :math:`\beta` integration (:math:`S_y` rotation) for the spin
   quantum-number projection in actual numerical calculation.

-  ``NSPStot``

   **Type :** int-type ( greater than 0, default value: 0)

   **Description :** The spin quantum-number.

-  ``NMPTrans``

   **Type :** nonzero integer (required)

   **Description :** The absolute value gives the number of the momentum
   and lattice translational quantum-number projection. When the value
   is negative, the mode of anti-periodic condition turns on. The
   quantum-number projection uses the first ``abs(NMPTrans)`` patterns
   and their weights from the ``TransSym`` file. The value must be
   nonzero and ``abs(NMPTrans)`` must not exceed ``NQPTrans`` declared
   by that file. In the case of not applying the projection, this value
   must be equal to 1 (or -1 for an anti-periodic identity pattern).

-  ``NSROptItrStep``

   **Type :** int-type (Positive integer, default value: 1000)

   **Description :** The whole step number to optimize variational
   parameters by SR method. Only used for ``NVMCCalMode`` =0.

-  ``NSROptItrSmp``

   **Type :** positive integer (default value: 100)

   **Description :** For ``NVMCCalMode=0``, the optimized parameters are
   averaged over the last ``NSROptItrSmp`` optimization steps. If
   ``NSROptItrStep < 100``, set ``NSROptItrSmp`` explicitly to a value
   between 1 and ``NSROptItrStep`` (inclusive).

-  ``DSROptRedCut``

   **Type :** double-type (default value: 0.001)

   **Description :** The stabilized factor for the SR method by
   truncation of redundant directions corresponding to
   :math:`\varepsilon_{\rm wf}` in the ref.
   [Tahara2008_ ].

-  ``DSROptStaDel``

   **Type :** double-type (default value: 0.02)

   **Description :** The stabilized factor for the SR method by
   modifying diagonal elements in the overwrap matrix corresponding to
   :math:`\varepsilon` in the ref. [Tahara2008_ ].

-  ``DSROptStepDt``

   **Type :** double-type

   **Description :** The time step using in the SR method.

-  ``NSROptCGMaxIter``

   **Type :** int-type (default value: 0)

   **Description :** The maximum number of CG steps for the SR method.
   If this is zero or negative, CG steps will be run as many as the size
   of :math:`S` matrix at maximum. Only used for ``NSRCG``!=0.

-  ``DSROptCGTol``

   **Type :** double-type (default value: 1.0e-10)

   **Description :** The convergence condition of a CG step in the SR
   method. CG method runs until the root mean square of the residues
   becomes below this value. Only used for ``NSRCG``!=0.

-  ``NVMCWarmUp``

   **Type :** int-type (Positive integer, default value: 10)

   **Description :** Idling number for the Malkov chain Montecarlo
   Methods.

-  ``NVMCInterval``

   **Type :** int-type (Positive integer, default value: 1)

   **Description :** The interval step between samples. The local update
   will be performed ``Nsite`` × ``NVMCInterval`` times.

-  ``NVMCSample``

   **Type :** int-type (Positive integer, default value: 1000)

   **Description :** The sample numbers to calculate the expected
   values.

-  ``NExUpdatePath``

   **Type :** int-type (Non-negative integer)

   **Description :** The option for local updates. The choices are
   0: hopping, 1: exchange or hopping, 2: exchange, 3: KondoGC update
   (hopping or exchange/local-spin-flip), 4: t-J spin hopping,
   5: t-J update (exchange or spin hopping), and 6: doublon-only
   sampling by pair hopping. The choice between 4 and 5 selects the
   local-update path for the t-J Hilbert space; it is not the switch for
   :math:`S_z` conservation. The spin sector is specified separately,
   for example by ``2Sz`` in fixed-:math:`S_z` calculations. For the
   t-J choices 4 and 5, ``BackFlow`` and ``LocSpin`` are not supported.
   Since double occupancy is excluded, the electron number must not
   exceed ``Nsite``. In addition, ``NExUpdatePath=4`` requires at least
   one empty site for spin hopping, so ``Ncond < Nsite`` (or
   ``2*Nelectron < Nsite``) is required. ``NExUpdatePath=5`` allows
   ``Ncond <= Nsite`` (or ``2*Nelectron <= Nsite``). For
   ``NExUpdatePath=6``, the
   sampled local states are restricted to empty and doublon states,
   :math:`(n_{\uparrow}, n_{\downarrow})=(0,0)` or :math:`(1,1)`.
   This mode requires ``0 < Ne < Nsite`` and an anti-parallel-spin
   ``Orbital`` input. It currently does not support ``LocSpin``,
   ``BackFlow``, RBM, or ``OrbitalGeneral``/FSZ inputs.

   If ``InUpdateWeight`` is absent, ``NExUpdatePath=2`` uses its legacy
   selector unchanged: exchange only for fixed-:math:`S_z` or non-FSZ
   calculations, and equal-probability exchange/local-spin-flip for
   ``OrbitalGeneral`` with ``2Sz=-1``. See ``updateweight.def`` below for
   the optional weighted selector and pair-spin-flip kernel.

-  ``RndSeed``

   **Type :** int-type

   **Description :** The initial seed of generating random number. For
   MPI parallelization, the initial seeds are given by ``RndSeed`` +my
   rank+1 at each ranks.

-  ``NSplitSize``

   **Type :** int-type (Positive integer, default value: 1)

   **Description :** The number of MPI processes in one inner MPI
   parallel group. The parallelization target depends on the calculation
   stage.

   During sample generation (``VMCMakeSample*``), both parameter
   optimization and physical-quantity calculations split the
   quantum-number projection index over the ``NQPFull`` points in this
   group. Here
   ``NQPFull = NSPGaussLeg * NMPTrans * NQPOptTrans``, and
   ``NQPOptTrans`` is 1 unless ``OptTrans`` mode is used.

   After samples are generated, the main evaluation stage
   (``VMCMainCal*``) splits Monte Carlo samples (``NVMCSample``), not
   projection points. Each process evaluates all projection points for
   its assigned samples. This stage accumulates SR quantities in
   parameter optimization and observables in physical-quantity
   calculations.

   ``NSplitSize`` must be greater than or equal to 1. If the total number
   of MPI processes is not divisible by ``NSplitSize``, the last group is
   smaller and load imbalance can occur. Direct SR with ``NStore=0`` or
   ``NStore=1`` supports ``NSplitSize > 1``. Set ``NSRCG=0`` for
   ``NSplitSize > 1`` because the SR-CG stored :math:`O` matvec path does
   not support the inner MPI split.

-  ``OutputDir``

   **Type :** string-type (blank parameter not allowed, default value: output)

   **Description :** Directory where output files are written. A relative
   path is resolved against the current directory at run time. The
   directory and its missing parents are created if they do not exist.
   Output file names become ``OutputDir``/``CDataFileHead`` and
   ``OutputDir``/``CParaFileHead``, each of which must be at most 191
   bytes long. ``greenr2k`` also reads correlation functions from and
   writes its results to ``OutputDir``. ``zvo_gc.dat`` is always written
   to the current directory regardless of ``OutputDir``.

-  ``NStore``

   **Type :** int-type (0 or 1, default value: 1)

   **Description :** The option of applying matrix-matrix product to
   calculate expected values :math:`\langle O_k O_l \rangle` (0: off, 1:
   on). This speeds up calculation but increases the amount of memory
   usage from :math:`O(N_\text{p}^2)` to
   :math:`O(N_\text{p}^2) + O(N_\text{p}N_\text{MCS})`, where
   :math:`N_\text{p}` is the number of the variational parameters and
   :math:`N_\text{MCS}` is the number of Monte Carlo sampling. For direct
   SR (``NSRCG=0``), this option can be used with ``NSplitSize > 1``.

-  ``NSRCG``

   **Type :** int-type (0, 1 or 2, default value: 0)

   **Description :** The option of solving :math:`Sx=g` in the SR method
   without constructing :math:`S`
   matrix [NeuscammanUmrigarChan_ ]. (0: off, 1: on, 2: on with the
   diagonal scaling of ``useDiagScale``). Any other value is rejected
   as an input error.
   This reduces the amount of memory usage from
   :math:`O(N_\text{p}^2) + O(N_\text{p}N_\text{MCS})` to
   :math:`O(N_\text{p}) + O(N_\text{p}N_\text{MCS})` when
   :math:`N_\text{p} > N_\text{MCS}`. ``NSRCG`` cannot be combined with
   ``NSplitSize > 1``. This restriction is specific to the inner MPI
   split; when ``NSplitSize=1``, SR-CG still uses the stored
   :math:`O` path internally.

-  ``useDiagScale``

   **Type :** int-type (0 or 1, default value: 0)

   **Description :** The option of using the point Jacobi method (scaling by diagonal elements of :math:`S` matrix) when solving the linear equation :math:`Sx=g` in the SR method by CG method (0: off, 1: on, ``NSRCG`` must be 1).

   ``NSRCG=2`` is also accepted as a shortcut and is internally treated as
   ``NSRCG=1`` with ``useDiagScale=1``.

-  ``NSRCGFallback``

   **Type :** int-type (0 or 1, default value: 0)

   **Description :** The option of retrying the other SR-CG solver when the
   selected solver does not converge or becomes numerically unstable (0: off,
   1: on). Standard CG falls back to DiagScale-CG, and DiagScale-CG falls back
   to standard CG.

-  ``NSRCGAbortOnFail``

   **Type :** int-type (0 or 1, default value: 1)

   **Description :** The option of aborting the calculation when SR-CG fails
   after the optional fallback (0: warn and continue with the approximate
   solution, 1: abort).

   By default, ``NSRCGFallback=0`` and ``NSRCGAbortOnFail=1``.  With these
   settings, a non-converged or numerically unstable SR-CG solve is treated as
   an input or numerical failure.  Increase ``NVMCSample``, adjust the SR-CG
   tolerance/iteration limit, or enable ``useDiagScale`` when the overlap
   matrix is too noisy or ill-conditioned.  ``useDiagScale=1`` selects the
   point-Jacobi preconditioned CG solver, which can improve convergence.

-  ``RescaleSmat``

   **Type :** int-type (0 or 1, default value: 0)

   **Description :** The option of rescaling Slater-related blocks in SR-CG
   before solving :math:`Sx=g` (0: off, 1: on). ``RescaleSmat=1`` requires
   ``NSRCG=1`` (the rescaling is only applied along the SR-CG path).
   Typical settings for SR-CG in ``ModPara`` are:

   ::

       NSRCG = 1
       useDiagScale = 1
       RescaleSmat = 1

-  ``NneuronGeneral``

   **Type :** int-type (default value: 0)

   **Description :** The number of neurons :math:`N_{\rm General RBM}` in the hidden layer of RBM.

-  ``DPhononSigma``

   **Type :** double-type (default value: 1.5)

   **Description :** Width of the proposals for the oscillator coordinates in a
   calculation with electron-phonon coupling. It is used only when ``PhononOmega``
   is given. See :ref:`electronphonon` for details.

UpdateWeight file (updateweight.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This optional file sets relative, unnormalized probabilities for the
local-update kernels of ``NExUpdatePath=2``. It is enabled by adding
``InUpdateWeight updateweight.def`` to ``namelist.def``. Omitting the file
preserves the legacy selector, random-number consumption, and ``zvo_time``
column layout.

::

    ================================
    NUpdateWeight 3
    ================================
    ========UpdateType Weight=======
    ================================
    Exchange          1.0
    LocalSpinFlip     1.0
    PairSpinFlip      1.0

The second header line gives the number of data rows. Each following data
row contains a supported kernel name and a finite, non-negative weight.
Rows may appear in any order; omitted supported kernels have weight zero.
Duplicate and unknown names, extra tokens, a non-positive total, or use with
an update path other than 2 terminate the calculation. The weights are
normalized internally and printed at input time.

``LocalSpinFlip`` requires ``OrbitalGeneral`` and ``2Sz=-1``.
Setting its weight to zero deliberately conserves the parity of the number
of up spins. This is appropriate when sampling a declared fixed-parity
sector. If the target distribution has nonzero weight in both parity
sectors, a positive ``LocalSpinFlip`` weight is necessary, and accepted
local-spin-flip moves must be observed; a positive proposal weight alone
does not guarantee ergodicity.

Enabling this file consumes one random number for every kernel selection,
even when only one kernel has positive weight. Consequently, a weighted run
does not preserve the legacy random-number stream merely because it selects
the same kernel sequence. Random-number-stream compatibility is guaranteed
only when ``InUpdateWeight`` is omitted.

``PairSpinFlip`` flips two distinct local spins with the same initial spin.
It additionally requires ``Ncond=0``, ``NLocalSpin=Nsite``, and ``LocSpin=1``
at every site. A pair with opposite initial spins is counted as a rejected
proposal; the weights are not renormalized according to the current state.
This keeps the proposal probabilities state independent and symmetric under
the reverse move. When this file is active, pair-spin-flip proposal and
acceptance counters are appended to ``zvo_time``.

LocSpin file (locspn.def)
~~~~~~~~~~~~~~~~~~~~~~~~~

This file determines sites with localized spins. An example of the
file format is shown as follows.

::

    ================================
    NlocalSpin     6
    ================================
    ========i_0LocSpn_1IteElc ======
    ================================
        0      1
        1      0
        2      1
        3      0
        4      1
        5      0
        6      1
        7      0
        8      1
        9      0
       10      1
       11      0

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -: [int02] [int03]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of localized spins. You
   can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of localized spins.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int02 ] :math:`<` ``Nsite``).

-  [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer for selecting an electron state whether
   localized spin or itinerant electron states (0: Itinerant electron
   state, 1: localized spin state with :math:`S=1/2`).

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of localized spins indicated by
   [ int03 ].

-  A program is terminated, when [ int02 ] is
   different from the total number of sites.

-  A program is terminated under the condition
   [ int02 ] :math:`<0` or
   ``Nsite`` :math:`\leq` [ int02 ].

Trans file (trans.def)
~~~~~~~~~~~~~~~~~~~~~~

If a coefficient in ``Trans`` or ``InterAll`` has a nonzero imaginary
part, use ``ComplexType 1`` in the orbital definition. A state with real
pair amplitudes can be supplied by setting their imaginary parts to zero.
General-orbital BackFlow already evaluates complex local energies with real
orbitals when ``NLanczosMode=0``.

The Hamiltonian for general one-body interactions

.. math::

   \begin{aligned}
   {\cal H}_{T} =-\sum_{ij\sigma_1\sigma_2}
   t_{ij\sigma_1\sigma_2}c_{i\sigma_1}^{\dagger}c_{j\sigma_2},\end{aligned}

is added to the whole Hamiltonian by setting the parameters
:math:`t_{ij\sigma_1\sigma2}`. An example of the file format is shown
as follows.

::

    ========================
    NTransfer      24
    ========================
    ========i_j_s_tijs======
    ========================
        0     0     2     0   1.000000  0.000000
        2     0     0     0   1.000000  0.000000
        0     1     2     1   1.000000  0.000000
        2     1     0     1   1.000000  0.000000
        2     0     4     0   1.000000  0.000000
        4     0     2     0   1.000000  0.000000
        2     1     4     1   1.000000  0.000000
        4     1     2     1   1.000000  0.000000
        4     0     6     0   1.000000  0.000000
        6     0     4     0   1.000000  0.000000
        4     1     6     1   1.000000  0.000000
        6     1     4     1   1.000000  0.000000
        6     0     8     0   1.000000  0.000000
        8     0     6     0   1.000000  0.000000
    …

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3-5: Header

-  Lines 6-: [int02]  [int03]  [int04]  [int05]  [double01]  [double02]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of transfer integrals.
   You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of transfer
   integrals.

-  [ int02 ], [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int02 ],  [ int04 ] :math:`<` ``Nsite``).

-  [ int03 ], [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a spin index,

   0: up-spin,

   1: down-spin.

-  [ double01 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** A value for a real part of
   :math:`t_{ij\sigma_1\sigma_2}`.

-  [ double02 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** A value for an imaginary part of
   :math:`t_{ij\sigma_1\sigma_2}`.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  Blank line is not allowed.

-  A program is terminated, when [ int01 ] is
   different from the total number of transfer integrals defined in this
   file.

-  A program is terminated, when
   [ int02 ]-[ int05 ] are out of
   range from the defined values.

-  Since Hamiltonian must be Hermitian, the following relation must be
   satisfied,
   :math:`t_{ij\sigma_1\sigma_2}=t_{ji\sigma_2\sigma_1}^{\dagger}`.

InterAll file
~~~~~~~~~~~~~

The Hamiltonian for general two-body interactions

.. math::

   \begin{aligned}
   {\cal H}_I =\sum_{i,j,k,l}\sum_{\sigma_1,\sigma_2, \sigma_3, \sigma_4}
   I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}
   c_{i\sigma_1}^{\dagger}c_{j\sigma_2}c_{k\sigma_3}^{\dagger}c_{l\sigma_4}.
   \end{aligned}

is added to the whole Hamiltonian by setting the parameters
:math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}`. An example of file
format is shown as follows.

::

    ======================
    NInterAll      36
    ======================
    ========zInterAll=====
    ======================
    0    0    0    1    1    1    1    0   0.50  0.0
    0    1    0    0    1    0    1    1   0.50  0.0
    0    0    0    0    1    0    1    0   0.25  0.0
    0    0    0    0    1    1    1    1  -0.25  0.0
    0    1    0    1    1    0    1    0  -0.25  0.0
    0    1    0    1    1    1    1    1   0.25  0.0
    2    0    2    1    3    1    3    0   0.50  0.0
    2    1    2    0    3    0    3    1   0.50  0.0
    2    0    2    0    3    0    3    0   0.25  0.0
    2    0    2    0    3    1    3    1  -0.25  0.0
    2    1    2    1    3    0    3    0  -0.25  0.0
    2    1    2    1    3    1    3    1   0.25  0.0
    4    0    4    1    5    1    5    0   0.50  0.0
    4    1    4    0    5    0    5    1   0.50  0.0
    4    0    4    0    5    0    5    0   0.25  0.0
    4    0    4    0    5    1    5    1  -0.25  0.0
    4    1    4    1    5    0    5    0  -0.25  0.0
    4    1    4    1    5    1    5    1   0.25  0.0
    ...

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -:
   [int02] [int03] [int04] [int05] [int06] [int07] [int08] [int09] [double01] [double02]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of generalized two body
   interactions. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of generalized two
   body interactions.

-  [ int02 ], [ int04 ],
   [ int06 ], [ int08 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int02 :math:`],  [` int04 ], [ int06 ], [ int08 ] :math:`<` ``Nsite``).

-  [ int03 ], [ int05 ],
   [ int07 ], [ int09 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a spin index,

   0: up-spin,

   1: down-spin.

-  [ double01 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** A value for a real part of
   :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}`.

-  [ double02 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** A value for an imaginary part of
   :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}`.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  Since Hamiltonian must be Hermitian, the following relation must be
   satisfied,
   :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}=I_{lkji\sigma_4\sigma_3\sigma_2\sigma_1}^{\dagger}`.

-  A program is terminated, when [ int01 ] is
   different from the total number of generalized two body interactions
   defined in this file.

-  A program is terminated, when
   [ int02 ]-[ int09 ] are out of
   range from the defined values.

-  In the anti-parallel grand-canonical mode a term may contain spin-flip
   factors when :math:`\sigma_1-\sigma_2+\sigma_3-\sigma_4=0`; a term with a
   nonzero coefficient that changes :math:`S^z` is rejected.

Independent Lanczos operator files (lstrans.def, lsinterall.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``LsTrans`` and ``LsInterAll`` define an operator :math:`H'` that is
independent of the physical Hamiltonian. Their file formats and sign
conventions are exactly those of ``Trans`` and ``InterAll``: an ``LsTrans``
row contributes :math:`-t c^\dagger c`, while an ``LsInterAll`` row is
applied in the written CACA order. Either component may be omitted, but the
combined operator must be nonempty, real, Hermitian, and preserve particle
number and :math:`S_z`. mVMC checks row-level finite/index/sector conditions;
the input generator is responsible for Hermitian closure.

NBodyInterAll file (nbodyinterall.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file adds variable-order :math:`N`-body interaction terms to the
Hamiltonian:

.. math::

   {\cal H}_{N} =
   \sum_{\alpha} V_{\alpha}
   \prod_{a=1}^{N_{\alpha}}
   c_{i_{\alpha a}\sigma_{\alpha a}}^{\dagger}
   c_{j_{\alpha a}\tau_{\alpha a}}.

The factors are applied in the order written on each data line. The
program does not add Hermitian conjugates automatically; provide every
term required by the intended Hamiltonian.

::

    =============================================
    NNBodyInterAll   3
    =============================================
    ======== NBodyInterAll interactions =========
    =============================================
        1     0     0     2     0    0.37    0.21
        2     0     0     2     0     5     1     1     1   -0.28    0.16
        3     0     0     2     0     1     0     3     0     5     1     1     1    0.22   -0.17

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -:
   [N] [i_1] [sigma_1] [j_1] [tau_1] ... [i_N] [sigma_N] [j_N] [tau_N] [double01] [double02]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of :math:`N`-body
   Hamiltonian terms. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of :math:`N`-body
   Hamiltonian terms.

-  [ N ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** The order of the interaction term. It must be
   positive.

-  [ i_a ], [ j_a ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** Integers giving site indices
   (0 :math:`\leq` [ i_a ], [ j_a ] :math:`<` ``Nsite``).

-  [ sigma_a ], [ tau_a ]

   **Type :** int-type (blank parameter not allowed)

   | **Description :** Integers giving spin indices,
   | 0: up-spin,
   | 1: down-spin.

-  [ double01 ], [ double02 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** Real and imaginary parts of the interaction
   coefficient.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  Each term line must contain exactly :math:`1 + 4N + 2` fields.

-  A program is terminated, when [ int01 ] is different from the total
   number of :math:`N`-body Hamiltonian terms defined in this file.

-  A program is terminated, when site or spin indices are out of range,
   or when coefficients are non-finite.

-  In orbital modes that do not allow spin-changing contractions, each
   factor must satisfy :math:`\sigma_a = \tau_a`. Spin-changing factors
   require orbital-general mode, or the anti-parallel grand-canonical mode
   in which the whole term must conserve :math:`S^z`
   (:math:`\sum_a(\sigma_a-\tau_a)=0`, see ``NGrandCanonical``).

-  ``NBodyInterAll`` contributes to the normal energy output; it does
   not create a separate interaction-output file.

-  Real local-energy kernels and N-body Lanczos corrections are not
   implemented. Complex variational parameters are therefore required,
   and ``NLanczosMode`` must be 0 whenever ``NBodyInterAll`` is present.

-  BackFlow supports terms of any positive input order. With the normal
   ``Orbital`` / ``OrbitalAntiParallel`` format, every factor must
   conserve spin. With ``OrbitalGeneral`` / FSZ, spin-changing factors
   are accepted only when ``2Sz=-1``.

-  After algebraic reduction, non-FSZ BackFlow dispatches effective
   order 1 to the one-body kernel and rebuilds the complete candidate
   BackFlow Slater/Pfaffian state for effective order 2 or greater.
   BF-FSZ uses its validated order-1/order-2 dispatch and rebuilds higher
   orders. A genuine effective order of 3 or greater therefore costs one
   full BackFlow Slater/Pfaffian construction per surviving term.

-  Native ``PairHop``, ``Exchange``, and ``InterAll`` inputs are
   evaluated with the BackFlow two-body Green function in both the normal
   ``Orbital`` / ``OrbitalAntiParallel`` format and ``OrbitalGeneral`` /
   FSZ. ``NBodyInterAll`` is only needed for terms of order three or
   higher. FSZ BackFlow with ``reweight=1`` is rejected; non-FSZ BackFlow
   applies the measurement reweighting factor like the no-BackFlow path.

CoulombIntra file (coulombintra.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The Hamiltonian for the coulombintra interactions

.. math::

   {\cal H}_U =\sum_{i}U_i n_ {i \uparrow}n_{i \downarrow}

is added to the whole Hamiltonian by setting :math:`U_i`. An example of
the file format is shown as follows.

::

    ======================
    NCoulombIntra 6
    ======================
    ========i_0LocSpn_1IteElc ======
    ======================
       0  4.000000
       1  4.000000
       2  4.000000
       3  4.000000
       4  4.000000
       5  4.000000

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -: [int02] [double01]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of on-site interactions.
   You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of on-site
   interactions.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int02 ] :math:`<` ``Nsite``).

-  [ double01 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** A value for :math:`U_i`.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of on-site interactions defined in
   this file.

-  A program is terminated, when [ int02 ] is out of
   range from the defined values.

CoulombInter file (coulombinter.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The Hamiltonian for the coulombinter interactions

.. math::

   {\cal H}_V = \sum_{i,j}V_{ij} n_ {i} n_{j}

is added to the whole Hamiltonian by setting :math:`V_{ij}`. An example
of the file format is shown as follows.

::

    ======================
    NCoulombInter 6
    ======================
    ========CoulombInter ======
    ======================
       0     1  1.0000
       1     2  1.0000
       2     3  1.0000
       3     4  1.0000
       4     5  1.0000
       5     0  1.0000

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -: [int02] [int03] [double01]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of off-site
   interactions. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of off-site
   interactions.

-  [ int02 ], [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int02 ], [ int03 ] :math:`<` ``Nsite``).

-  [ double01 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** A value for :math:`V_{ij}`.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of off-site interactions defined in
   this file.

-  A program is terminated, when either [ int02 ] or
   [ int03 ] are out of range from the defined values.

Hund file (hund.def)
~~~~~~~~~~~~~~~~~~~~

The Hamiltonian for Hund couplings

.. math::

   {\cal H}_H =-\sum_{i,j}J_{ij}^{\rm Hund} (n_{i\uparrow}n_{j\uparrow}+n_{i\downarrow}n_{j\downarrow})

is added to the whole Hamiltonian by setting the parameters
:math:`J_{ij}^{\rm Hund}`. An example of the file format is shown as
follows.

::

    ======================
    NHund 6
    ======================
    ========Hund ======
    ======================
       0     1 -0.250000
       1     2 -0.250000
       2     3 -0.250000
       3     4 -0.250000
       4     5 -0.250000
       5     0 -0.250000

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -: [int02] [int03] [double01]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of Hund couplings. You
   can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of Hund couplings.

-  [ int02 ], [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int02 ], [ int03 ] :math:`<` ``Nsite``).

-  [ double01 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** A value for :math:`J_{ij}^{\rm Hund}`.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of Hund couplings defined in this
   file.

-  A program is terminated, when either [ int02 ] or
   [ int03 ] are out of range from the defined values.

PairHop file
~~~~~~~~~~~~

The Hamiltonian for PairHop couplings

.. math::

   {\cal H}_P=\sum_{i,j}J_{ij}^{\rm Pair} (c_ {i \uparrow}^{\dagger}c_{j\uparrow}c_{i \downarrow}^{\dagger}c_{j  \downarrow}
   +c_{j \downarrow}^{\dagger}c_{i  \downarrow}c_ {j \uparrow}^{\dagger}c_{i\uparrow})

is added to the whole Hamiltonian by setting the parameters
:math:`J_{ij}^{\rm Pair}`. An example of the file format is shown as
follows.

::

    ======================
    NPairhop 6
    ======================
    ========Pairhop ======
    ======================
       0     1  0.50000
       1     2  0.50000
       2     3  0.50000
       3     4  0.50000
       4     5  0.50000
       5     0  0.50000

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -: [int02] [int03] [double01]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of PairHop couplings.
   You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of PairHop
   couplings.

-  [ int02 ], [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int02 ], [ int03 ] :math:`<` ``Nsite``).

-  [ double01 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** A value for :math:`J_{ij}^{\rm Pair}`.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of PairHop couplings defined in this
   file.

-  A program is terminated, when either [ int02 ] or
   [ int03 ] are out of range from the defined values.

Exchange file (exchange.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The Hamiltonian for exchange couplings

.. math::

   {\cal H}_E  =\sum_{i,j}J_{ij}^{\rm Ex}
   (c_ {i \uparrow}^{\dagger}c_{j\uparrow}c_{j \downarrow}^{\dagger}c_{i  \downarrow}
   +c_ {i \downarrow}^{\dagger}c_{j\downarrow}c_{j \uparrow}^{\dagger}c_{i  \uparrow})

is added to the whole Hamiltonian by setting :math:`J_{ij}^{\rm Ex}`.
Note that, for spin systems, the definition of the Exchange is different from that in HPhi.
An example of the file format is shown as follows.

::

    ======================
    NExchange 6
    ======================
    ========Exchange ======
    ======================
       0     1  0.50000
       1     2  0.50000
       2     3  0.50000
       3     4  0.50000
       4     5  0.50000
       5     0  0.50000

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3-5: Header

-  Lines 6-: [int02] [int03] [double01]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of Exchange couplings.
   You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of Exchange
   couplings.

-  [ int02 ], [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int02 ], [ int03 ] :math:`<` ``Nsite``).

-  [ double01 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** A value for :math:`J_{ij}^{\rm Ex}`.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of Exchange couplings defined in this
   file.

-  A program is terminated, when either [ int02 ] or
   [ int03 ] are out of range from the defined values.

Gutzwiller file (gutzwiller.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file sets the calculation conditions of Gutzwiller factors

.. math::

   {\cal P}_G=\exp\left[ \sum_i g_i n_{i\uparrow} n_{i\downarrow} \right].

A site number :math:`i` and the variational parameters :math:`g_i` are
specified. An example of the file format is shown as follows.

::

    ======================
    NGutzwillerIdx 2
    ComplexType 0
    ======================
    ======================
       0     0
       1     0
       2     0
       3     1
    (continue...)
      12     1
      13     0
      14     0
      15     0
       0     1
       1     0

File format
^^^^^^^^^^^

In the following, we define the whole number of sites as :math:`N_s` and
variational parameters as :math:`N_g`, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`N_s`): [int03] [int04]

-  Lines (6+ :math:`N_s`) - (5+ :math:`N_s` + :math:`N_g`):
   [int05] [int06]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters :math:`g_i`. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters :math:`g_i`.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A label for the parameter type (for example,
   ``ComplexType``).

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** Use ``0`` for the real-valued Gutzwiller parameters :math:`g_i`.
   A nonzero type is rejected even when the pair orbitals are complex.

-  [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int03 ] :math:`<` ``Nsite``).

-  [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   :math:`g_i` (0 :math:`\leq` [ int04 ] :math:`<` [ int01]).

-  [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters
   (0 :math:`\leq` [ int05 ] :math:`<` [ int01]).

-  [ int06 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int05] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when components of variational parameters
   are double counted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int06 ] are out of range from the defined values.

Jastrow file (jastrow.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~

This file sets the calculation conditions of Jastrow factors

.. math::

   {\cal P}_J=\exp\left[\frac{1}{2} \sum_{i\neq j} v_{ij} (n_i-1)(n_j-1)\right]

Site numbers :math:`i` :math:`j`, and the variational parameters
:math:`v_{ij}` are specified. An example of the file format is shown as
follows.

::

    ======================
    NJastrowIdx 5
    ComplexType 0
    ======================
    ======================
       0     1     0
       0     2     1
       0     3     0
     (continue...)
       0    1
       1    1
       2    1
       3    1
       4    1

File format
^^^^^^^^^^^

In the following, we define the total number of sites as :math:`N_s` and
variational parameters as :math:`N_j`, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`N_s\times (N_s-1))`: [int03] [int04] [int05]

-  Lines (6+ :math:`N_s\times (N_s-1)`) -
   (5+ :math:`N_s\times (N_s-1)` + :math:`N_j`): [int06] [int07]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters :math:`v_{ij}`. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters :math:`v_{ij}`.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A label for the parameter type (for example,
   ``ComplexType``).

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** Use ``0`` for the real-valued Jastrow parameters :math:`v_{ij}`.
   A nonzero type is rejected even when the pair orbitals are complex.

-  [ int03 ], [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int03 ], [ int04 ] :math:`<` ``Nsite``).

-  [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   :math:`v_{ij}` (0 :math:`\leq` [ int05 ] :math:`<` [ int01]).

-  [ int06 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters
   (0 :math:`\leq` [ int06 ] :math:`<` [ int01]).

-  [ int07 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int06] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int07 ] are out of range from the defined values.

Spin Jastrow file (spinjastrow.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file sets the calculation conditions of spin Jastrow factors

.. math::

   {\cal P}_{SJ}=\exp\left[\sum_{i<j} v^s_{ij} m_i m_j\right],
   \quad m_i=n_{i\uparrow}-n_{i\downarrow}.

Site numbers :math:`i` and :math:`j`, and the variational parameters
:math:`v^s_{ij}` are specified. An example of the file format is shown
as follows.

::

    ======================
    NSpinJastrowIdx 4
    ComplexType 0
    =====================
    =====================
       0     1     0
       0     2     1
       0     3     2
       1     0     0
     (continue...)
       0     1
       1     1
       2     1
       3     1

File format
^^^^^^^^^^^

In the following, we define the total number of sites as :math:`N_s` and
variational parameters as :math:`N_{sj}`, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`N_s\times (N_s-1)`): [int03] [int04] [int05]

-  Lines (6+ :math:`N_s\times (N_s-1)`) -
   (5+ :math:`N_s\times (N_s-1)` + :math:`N_{sj}`): [int06] [int07]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters :math:`v^s_{ij}`. You can freely give a name of the
   keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters :math:`v^s_{ij}`.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A label for the parameter type (for example,
   ``ComplexType``).

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** Use ``0`` for the real-valued SpinJastrow parameters :math:`v^s_{ij}`.
   A nonzero type is rejected even when the pair orbitals are complex.

-  [ int03 ], [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int03 ], [ int04 ] :math:`<` ``Nsite``).

-  [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   :math:`v^s_{ij}` (0 :math:`\leq` [ int05 ] :math:`<` [ int01]).

-  [ int06 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters
   (0 :math:`\leq` [ int06 ] :math:`<` [ int01]).

-  [ int07 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int06] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int07 ] are out of range from the defined values.

-  A program is terminated, when [ int03 ] and [ int04 ] indicate the
   same site.

-  Both directed pairs :math:`(i,j)` and :math:`(j,i)` must be specified
   for each pair of sites, and they must have the same parameter index.

BackFlow files (rangebf.def, bf.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The BackFlow correlation replaces the pair orbital :math:`f_{ij}` by a
configuration-dependent effective pair orbital :math:`f^b_{ij}`.
In Expert mode, BackFlow is enabled by specifying both ``BFRange`` and
``BF`` in ``namelist.def``. A calculation is terminated if only one of
them is specified.

::

    BFRange  rangebf.def
    BF       bf.def

``BFRange`` defines the neighbor list and distance shell used from each
center site. ``BF`` defines the BackFlow group and optimization flags
for the neighbor pairs. This is an Expert-mode input. Standard mode and
StdFace do not generate these files.

Wave function form
^^^^^^^^^^^^^^^^^^

The BackFlow pair-product wave function follows the lattice BackFlow
extension by Ido et al. [Ido2015_]. For lattice BackFlow correlations
in Slater determinants, see also Tocchio et al. [Tocchio2008_],
[Tocchio2011_]. Because the current implementation does not allow
BackFlow together with spin projection, the BackFlow trial wave function
can be written schematically as

.. math::

   |\Psi^b\rangle
     = {\cal P}_{\rm corr} {\cal L}_{K} |\phi^b\rangle ,

where :math:`{\cal P}_{\rm corr}` denotes the diagonal correlation
factors that are used together with BackFlow, and
:math:`{\cal L}_{K}` is the momentum projection. If no momentum
projection is used, :math:`{\cal L}_{K}` is the identity operator.
Expanded in real-space configurations :math:`x`,

.. math::

   {\cal L}_{K}|\phi^b\rangle
     = \sum_x \left(\frac{N}{2}\right)!
       \sum_{\boldsymbol R} e^{i{\boldsymbol K}\cdot{\boldsymbol R}}
       {\rm Pf}\left[X^b(x_{-{\boldsymbol R}})\right] |x\rangle .

Here :math:`N` is the number of electrons, :math:`{\boldsymbol R}` is a
translation vector, and :math:`{\rm Pf}` is the Pfaffian. If
:math:`i_n` and :math:`i_m` are the sites of the :math:`n`-th and
:math:`m`-th electrons in the translated configuration
:math:`x_{\boldsymbol R}`, the antisymmetric matrix :math:`X^b` is
defined by

.. math::

   X^b_{nm}(x_{\boldsymbol R})
     =
     f^b_{T_{\boldsymbol R}(i_n),T_{\boldsymbol R}(i_m)}
       (x_{\boldsymbol R})
     -
     f^b_{T_{\boldsymbol R}(i_m),T_{\boldsymbol R}(i_n)}
       (x_{\boldsymbol R}) .

BackFlow replaces the original pair orbital :math:`f_{ij}` with the
following configuration-dependent pair orbital :math:`f^b_{ij}(x)`:

.. math::

   f^b_{i_n i_m}(x)
     =
     \sum_{\mu,\nu=0}^{3}\sum_{\tau,\tau'}
     \eta^{\mu\nu}_{\tau\tau'}
     \Theta^{\mu\uparrow}_{i_n,i_n+\tau}(x)
     \Theta^{\nu\downarrow}_{i_m,i_m+\tau'}(x)
     \phi(i_n,i_n+\tau)\phi(i_m,i_m+\tau')
     f_{i_n+\tau,i_m+\tau'} .

:math:`\tau` and :math:`\tau'` run over the neighbor sites listed in
``BFRange``. :math:`\eta^{\mu\nu}_{\tau\tau'}` are the BackFlow
variational parameters, and mVMC stores their flattened representation
in ``ProjBF``. The ``BF`` file specifies the BackFlow group and
optimization flag for each :math:`(i,j,\tau,\tau')`. The current
implementation accepts only group 0.

:math:`\Theta` is a diagonal quantity that detects local doublon/holon
patterns in the configuration :math:`x`. With
:math:`h_{i\sigma}=1-n_{i\sigma}`,
:math:`D_i=n_{i\uparrow}n_{i\downarrow}`, and
:math:`H_i=(1-n_{i\uparrow})(1-n_{i\downarrow})`,

.. math::

   \begin{aligned}
   \Theta^{0\sigma}_{i,i+\tau}(x)
     &= \delta_{i,i+\tau},\\
   \Theta^{1\sigma}_{i,i+\tau}(x)
     &= \langle D_i H_{i+\tau}\rangle_x,\\
   \Theta^{2\sigma}_{i,i+\tau}(x)
     &=
     \langle
       n_{i\sigma}h_{i,-\sigma}
       n_{i+\tau,-\sigma}h_{i+\tau,\sigma}
     \rangle_x,\\
   \Theta^{3\sigma}_{i,i+\tau}(x)
     &=
     \langle
       D_i n_{i+\tau,-\sigma}h_{i+\tau,\sigma}
       + n_{i\sigma}h_{i,-\sigma}H_{i+\tau}
     \rangle_x .
   \end{aligned}

The no-BackFlow limit is :math:`\eta^{00}_{0,0}=1` and zero for the
other :math:`\eta` values. In mVMC input, this corresponds to
``ProjBF[0]=1`` and ``ProjBF[k>0]=0``.

The connection :math:`\phi(i,k)=\pm1` is specified by ``BFRange`` in
the same gauge as the hopping amplitudes. It multiplies each directed
center-to-neighbor channel, including both orientations of a pair.
The base term has :math:`\phi(i,i)=1`; occupation counts and the base-term
activation rule do not depend on the phase.

For a signed transformation :math:`U`, the evaluated channels use
:math:`\phi(Ui,Uk)\phi(Uj,Ul)`, together with the existing **center**
signs :math:`s_U(i)s_U(j)`. The reader checks
:math:`\phi(Ui,Uk)=s_U(i)s_U(k)\phi(i,k)` for every used transformation.
The neighbor signs that enter this identity must not be inserted a second
time as orbital signs. FSZ uses the composition of ``TransSym`` and
``OptTrans`` and its composed signs.

These statements express three distinct contracts. Local Z2 gauge changes
:math:`f_{ij}\mapsto g_i g_j f_{ij}` and
:math:`\phi(i,k)\mapsto g_i g_k\phi(i,k)` give the same transformation
of the BackFlow pair orbital. Translation covariance of an unprojected
ansatz additionally requires the original orbitals to be covariant under
the declared translation subgroup. Evaluation of a projected state uses
the transformed configuration and transformed bonds even for arbitrary
original orbitals; it does not assume that additional orbital symmetry.

Number of parameters
^^^^^^^^^^^^^^^^^^^^

The number of BackFlow variational parameters is determined from
``Nrange`` and ``NzBF`` in ``rangebf.def`` and ``NBackFlowIdx`` in
``bf.def`` as

.. math::

   \begin{aligned}
   N_{\rm rangeIdx}
     &= 3\frac{N_{\rm range}-1}{N_z^{\rm BF}} + 1,\\
   N_{\rm BFIdxTotal}
     &= \frac{N_{\rm rangeIdx}(N_{\rm rangeIdx}+1)}{2},\\
   N_{\rm ProjBF}
     &= N_{\rm BFIdxTotal} N_{\rm BackFlowIdx}.
   \end{aligned}

``Nrange`` is the number of listed sites for each center site, including
the center site itself. ``NzBF`` is the number of nonzero-distance sites
per shell. ``Nrange-1`` must be divisible by ``NzBF``.
The no-BackFlow identity point is ``ProjBF[0]=1`` and
``ProjBF[k>0]=0``. Setting all ``ProjBF`` values to zero is not the
no-BackFlow limit. If no initial-parameter file is supplied, mVMC uses
this identity initialization.

BFRange file (rangebf.def)
^^^^^^^^^^^^^^^^^^^^^^^^^^

The following example is a four-site periodic chain where each site uses
itself and its two nearest neighbors as the BackFlow range. In this
example, ``Nrange=3`` and ``NzBF=2``.
``rangebf.def`` has a 10-line header, and the body starts at line 11.
Lines 1-5 are the common mVMC ``*.def`` header. Lines 6-10 are an
additional BackFlow header. The ``Nrange`` line at line 7 is skipped by
the reader, but it should repeat line 2 for readability and consistency
with existing inputs.

::

    ====================
    Nrange 3 2
    ====================
    ====================
    ====================
    ====================
    Nrange 3 2
    ====================
    ====================
    ====================
    0 0 0
    0 3 1
    0 1 1
    1 1 0
    1 0 1
    1 2 1
    2 2 0
    2 1 1
    2 3 1
    3 3 0
    3 2 1
    3 0 1

File format
^^^^^^^^^^^

-  Lines 1-5: Common header. Line 2 must be ``Nrange`` [int01] [int02].

-  Lines 6-10: Additional BackFlow header. These lines are skipped when
   the body is read, but they cannot be omitted. It is recommended that
   line 7 also contains ``Nrange`` [int01] [int02].

-  Lines 11 - (10 + :math:`N_s \times` [int01]):
   [int03] [int04] [int05] [int06]

Parameters
^^^^^^^^^^

-  [ int01 ]

   **Type :** int-type (1 or larger)

   **Description :** Number of sites listed in the BackFlow range for
   each center site. The center site itself must be included.

-  [ int02 ]

   **Type :** int-type (1 or larger)

   **Description :** Number of nonzero-distance sites in one shell.
   [int01] - 1 must be divisible by [int02].

-  [ int03 ]

   **Type :** int-type

   **Description :** Center site index
   (0 :math:`\leq` [ int03 ] :math:`<` ``Nsite``).

-  [ int04 ]

   **Type :** int-type

   **Description :** Site index in the BackFlow range of [int03]
   (0 :math:`\leq` [ int04 ] :math:`<` ``Nsite``).

-  [ int05 ]

   **Type :** int-type

   **Description :** Distance-shell index. The center-site row must use
   0. Nonzero-distance shells must be between 1 and
   :math:`(N_{\rm range}-1)/N_z^{\rm BF}`.

User rules
^^^^^^^^^^

-  Exactly ``Nrange`` rows must be specified for each center site
   [int03].

-  Each center site must have the self row ``i i 0``. A row with
   ``i==j`` and a nonzero shell index, or a row with ``i!=j`` and shell
   index 0, is an error.

-  The same center/range pair ``(i,j)`` cannot be specified more than
   once.

-  The range relation must be mutual: if a non-self row ``i j ...`` lists
   site ``j`` in the range of center site ``i``, the reverse row ``j i ...``
   must also be present (the shell indices of the two rows need not
   coincide). The incremental BackFlow update assumes this mutuality when it
   collects the anchor sites whose Theta counts can change, so an
   asymmetric ``BFRange`` is rejected at input time with
   ``BFRange must be mutual``.

The optional fourth field [int06] is the boundary seam phase
:math:`\phi(i,j)`, an integer +1 or -1. For AP input (negative
``NMPTrans``), all rows must contain this field. For PBC, either all rows
have three fields (implicit +1) or all have four fields with +1. The
example above is the compatible PBC format. For an AP four-site chain,
append -1 to rows ``0 3 1`` and ``3 0 1``, and +1 to every other row.

Each physical body line must contain exactly three or four whitespace-separated
integers, with a uniform field count throughout the file. Blank lines,
comments, trailing fields or rows, numeric suffixes, and integer overflow
are rejected. A final newline is optional. Self phases must be +1 and
reverse bonds must have the same phase.

The phase specifies the boundary connection in the same gauge as the pair
orbitals, not the sign of the hopping amplitude. Use bonds with an unambiguous
boundary crossing; antipodal bonds along an AP direction (displacement L/2)
are outside this format's supported scope. Every translation row actually
used by ``abs(NMPTrans)`` must preserve the range, shell and phase according to
:math:`\phi(Ui,Uk)=s_U(i)s_U(k)\phi(i,k)`. In orbital-general mode this
includes the composition with every used OptTrans and its signs. Unused
translation rows impose no additional BackFlow symmetry. Identity-only
projection cannot verify the nontrivial boundary holonomy: the input generator
is responsible for the physical seam. Inconsistent used transforms are
rejected before sampling.

AP inputs and optimized parameters from the old phase-free definition describe
a different wavefunction. There is no compatibility switch; retain the old
binary, source/submodule revisions, inputs and parameter hashes to reproduce
those results, and reoptimize for the seam-phase definition.

BF file (bf.def)
^^^^^^^^^^^^^^^^

The ``BF`` file assigns BackFlow groups to the neighbor-pair
combinations defined by ``BFRange``. The current implementation supports
only ``NBackFlowIdx==1``, so the group index [int06] must always be 0.
``bf.def`` also has a 10-line header, and the body starts at line 11.
Lines 1-5 are the common mVMC ``*.def`` header. Lines 6-10 are an
additional BackFlow header. The ``NBackFlowIdx`` line at line 7 is
skipped by the reader, but it should repeat line 2 for readability and
consistency with existing inputs.

Example:

::

    ====================
    NBackFlowIdx 1
    ====================
    ====================
    ====================
    ====================
    NBackFlowIdx 1
    ====================
    ====================
    ====================
    0 0 0 0 0
    0 0 0 3 0
    0 0 0 1 0
    0 0 3 0 0
    0 0 3 3 0
    0 0 3 1 0
    (continue...)
    0 0
    1 0
    2 0
    (continue...)
    9 0

Compact form:

::

    ====================
    NBackFlowIdx 1
    ====================
    ====================
    ====================
    ====================
    NBackFlowIdx 1
    ====================
    ====================
    ====================
    BFCompact 1
    0 0
    1 0
    2 0
    (continue...)
    9 0

For ``NBackFlowIdx==1``, the compact form can be used to omit the
:math:`N_s^2 N_{\rm range}^2` BackFlow group rows. In this form all
BackFlow group indices for the neighbor-pair combinations are implicitly
0. The legacy full form shown above remains accepted.

File format
^^^^^^^^^^^

-  Lines 1-5: Common header. Line 2 must be ``NBackFlowIdx`` [int01].

-  Lines 6-10: Additional BackFlow header. These lines are skipped when
   the body is read, but they cannot be omitted. It is recommended that
   line 7 also contains ``NBackFlowIdx`` [int01].

-  Legacy full form, lines 11 -
   (10 + :math:`N_s^2 N_{\rm range}^2`):
   [int02] [int03] [int04] [int05] [int06]

-  Compact form: line 11 is ``BFCompact 1``.

-  The following :math:`N_{\rm ProjBF}` lines in either form:
   [int07] [int08]

Parameters
^^^^^^^^^^

-  [ int01 ]

   **Type :** int-type

   **Description :** Number of BackFlow groups. The current
   implementation accepts only 1.

-  [ int02 ], [ int03 ]

   **Type :** int-type

   **Description :** Original site pair :math:`(i,j)` corrected by
   BackFlow. Both indices must satisfy
   0 :math:`\leq` index :math:`<` ``Nsite``.

-  [ int04 ], [ int05 ]

   **Type :** int-type

   **Description :** Neighbor sites defined by ``BFRange``. [int04]
   must belong to the BackFlow range of [int02], and [int05] must belong
   to the BackFlow range of [int03].

-  [ int06 ]

   **Type :** int-type

   **Description :** BackFlow group index. The current implementation
   accepts only 0.

-  [ int07 ]

   **Type :** int-type

   **Description :** Index of the BackFlow variational parameter
   ``ProjBF``. All indices from 0 to ``NProjBF`` - 1 must be specified
   exactly once.

-  [ int08 ]

   **Type :** int-type

   **Description :** Optimization flag for the ``ProjBF`` parameter
   specified by [int07] (0: fixed, 1: optimized). The imaginary part of
   ``ProjBF[0]`` is always fixed.

User rules
^^^^^^^^^^

-  Both ``BFRange`` and ``BF`` must be specified in ``namelist.def``.

-  In the legacy full form, the site rows in ``BF`` must contain every
   combination of
   :math:`i,j`, :math:`x_0 \in {\rm BFRange}(i)`, and
   :math:`x_1 \in {\rm BFRange}(j)` exactly once. The number of rows is
   :math:`N_s^2 N_{\rm range}^2`.

-  In the compact form, line 11 must be ``BFCompact 1`` and the site rows
   are omitted. This compact form is accepted only when
   ``NBackFlowIdx==1``; the omitted BackFlow group indices are treated as
   0.

-  ``ProjBF[0]`` also controls the BackFlow base term. For the identity
   initial point, set ``ProjBF[0]=1``. If an initial-parameter or restart
   file is used, the imaginary part of ``ProjBF[0]`` should be zero.

Limitations
^^^^^^^^^^^

BackFlow is currently available only under the following conditions.
Inputs outside this range are rejected.

-  Only ``NBackFlowIdx==1`` is supported. Multiple BackFlow groups are
   not supported.

-  The local update path must be ``NExUpdatePath==0`` (hopping) or
   ``NExUpdatePath==1`` (hopping and exchange) for the normal
   ``Orbital`` / ``OrbitalAntiParallel`` (non-FSZ) sampler. With
   ``OrbitalGeneral`` (FSZ) only ``NExUpdatePath==0`` is supported.
   t-J update paths, Kondo updates, doublon-only updates, and the
   ``NExUpdatePath>=2`` pure-spin / weighted local update paths are not
   supported.

-  Pair orbitals may use the normal ``Orbital`` /
   ``OrbitalAntiParallel`` format or ``OrbitalGeneral`` / FSZ. With
   ``OrbitalGeneral``, both a fixed :math:`S_z` sector and ``2Sz=-1``
   are supported. ``2Sz=-1`` enables the conduction-electron hopping /
   spin-flip sampler and spin-changing ``Transfer``, ``OneBodyG``, and
   ``TwoBodyG`` operators. BackFlow with localized spins is not
   supported.

-  Spin projection is not supported. Use ``NSPGaussLeg==1``.

-  RBM, Twist, and ``NQPOptTrans>1`` are not supported. Periodic and
   anti-periodic (negative ``NMPTrans``, ``APFlag=1``) translation
   patterns are supported.
   ``reweight=1`` is accepted for non-FSZ BackFlow (including BackFlow N-body
   inputs) and applies the same reweighting factor as the no-BackFlow
   measurement; it is still rejected for BF-FSZ. Single Lanczos Step is available only with
   ``NVMCCalMode=1`` and ``NLanczosMode=1``; its Hamiltonian is limited
   to ``Transfer`` and diagonal number-operator interactions.
   Spin-changing ``Transfer`` with ``OrbitalGeneral`` / FSZ additionally
   requires ``2Sz=-1``. ``NLanczosMode>=2``, the second Lanczos step,
   and BackFlow Lanczos corrections for ``NBodyG`` / ``NBodyInterAll``
   are not supported.

-  Momentum projection with ``abs(NMPTrans)>1`` is available with both
   ``OrbitalGeneral`` / FSZ and the normal ``Orbital`` /
   ``OrbitalAntiParallel`` format, for periodic and anti-periodic
   patterns. ``abs(NMPTrans)`` must not exceed ``NQPTrans`` in
   ``TransSym``. The normal non-FSZ format rejects ``OptTrans``; FSZ
   retains its existing ``OptTrans`` support subject to
   ``NQPOptTrans==1``. For non-FSZ ``abs(NMPTrans)>1``, sampling,
   Green functions, Hamiltonian, first Lanczos, and N-body evaluation
   use a correctness-first full Slater/Pfaffian rebuild. The same
   rebuild is used for a single-pattern input whose transformation is
   nonidentity or has a negative transformation sign. A single identity
   transformation with all-positive signs uses local Slater row updates
   for both periodic and anti-periodic boundaries. Pfaffian evaluation on
   the row-update route, and accepted Pfaffian/inverse evaluation on both
   non-FSZ routes, use the following block factorization. For the occupied
   matrix :math:`A`, the same-spin blocks are checked to be exactly zero and
   the opposite-spin :math:`N_e\times N_e` block :math:`F` is used through
   :math:`\operatorname{Pf}(A)=(-1)^{N_e(N_e-1)/2}\det(F)`. Accepted inverses
   are rebuilt from the same LU factorization of :math:`F` to avoid unstable
   rank-update cancellation. Proposal and Green-function evaluations on
   the full-rebuild route, and sampler recovery evaluations on either route,
   retain the direct :math:`2N_e\times 2N_e` Pfaffian factorization.
   Thus the legacy route counters describe Slater row updates, not an
   incremental Pfaffian/inverse formula or a guaranteed speedup.
   ``MVMC_BF_FORCE_CANONICAL_NONFSZ=1`` selects the full Slater rebuild as
   a manual fallback. This flag accepts only 0 or 1, is read on MPI rank 0
   and broadcast, and the chosen route and reason are printed at startup.
   Numerical failures are recovered with a checked evaluation of the same
   proposal and the same random number, or terminate the calculation if
   recovery fails; they are not treated as ordinary Metropolis rejections.
   This recovery applies only to sampler proposal/commit transactions. A
   numerical failure while evaluating a Hamiltonian or Green function stops
   the calculation immediately without changing the sampler state.

-  With the normal ``Orbital`` / ``OrbitalAntiParallel`` format, the
   Hamiltonian may contain ``Trans``, number-operator interactions
   (``CoulombIntra``, ``CoulombInter``, ``Hund``), and the two-body terms
   ``PairHop``, ``Exchange``, and ``InterAll`` (spin-conserving factor
   pairs). The two-body terms are evaluated with the BackFlow two-body
   Green function; the local-energy loop is OpenMP-parallel over terms.

-  With ``OrbitalGeneral`` / FSZ, ``PairHop``, ``Exchange``, and
   ``InterAll`` are also supported. Measurement outputs
   ``OneBodyG``, ``TwoBodyG``, and ``TwoBodyGEx`` support general spin
   labels. ``NBodyG`` and ``NBodyInterAll`` support general spin labels
   only when ``2Sz=-1``; in a fixed :math:`S_z` sector every N-body
   factor must conserve spin. Any BackFlow N-body input requires
   complex variational parameters and ``NLanczosMode=0``. When
   ``NLanczosMode=1`` is enabled, ``PairHop``, ``Exchange``,
   ``InterAll``, ``NBodyG``, and ``NBodyInterAll`` are outside the
   supported scope.

-  Standard mode and StdFace do not generate BackFlow inputs. To use
   BackFlow, prepare ``BFRange`` and ``BF`` manually as Expert-mode
   input files.

BackFlow N-body support matrix
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :widths: 28 17 20 35
   :header-rows: 1

   * - BackFlow mode or setting
     - ``NBodyG``
     - ``NBodyInterAll``
     - Conditions
   * - ``Orbital`` / ``OrbitalAntiParallel``
     - Supported
     - Supported
     - Complex parameters, spin-conserving factors, and
       ``NLanczosMode=0``.
   * - ``OrbitalGeneral`` / FSZ, fixed :math:`S_z`
     - Supported
     - Supported
     - Complex parameters, spin-conserving factors, and
       ``NLanczosMode=0``.
   * - ``OrbitalGeneral`` / FSZ, ``2Sz=-1``
     - Supported
     - Supported
     - Complex parameters; spin-changing factors are accepted;
       ``NLanczosMode=0``.
   * - Real variational parameters
     - Rejected
     - Rejected
     - No real BackFlow N-body measurement or local-energy kernel.
   * - ``reweight=1``
     - Accepted (non-FSZ)
     - Accepted (non-FSZ)
     - Non-FSZ BackFlow applies the measurement reweighting factor to every
       accumulated quantity, as the no-BackFlow measurement does. FSZ BackFlow
       still rejects ``reweight=1``.
   * - ``NLanczosMode>0``
     - Rejected
     - Rejected
     - N-body Lanczos corrections are not implemented.

DH2 file
~~~~~~~~

This file sets the calculation conditions of 2-site doublon-holon
correlation factors

.. math::

   {\cal P}_{d-h}^{(2)}= \exp \left[ \sum_t \sum_{n=0}^2
   (\alpha_{2nt}^d \sum_{i}\xi_{i2nt}^d+\alpha_{2nt}^h \sum_{i}\xi_{i2nt}^h)\right].

A site number :math:`i`, the two sites around :math:`i` site and the
variational parameters :math:`\alpha_{2nt}^{d(h)}` which have :math:`t`
kinds at each sites are specified. The details of the parameters
:math:`\alpha_{2nt}^{d(h)}` and the operator :math:`\xi_{i2nt}^{d(h)}`
are shown in ref. [Tahara2008_ ]. An example of the file
format is shown as follows.

::

    ====================================
    NDoublonHolon2siteIdx 2
    ComplexType 0
    ====================================
    ====================================
       0     5   15    0
       0    13    7    1
     (continue...)
      15     8    2    1
       0     1
    (continue...)
      11     1

File format
^^^^^^^^^^^

In the following, we define the total number of sites as :math:`N_s` and
variational parameters as :math:`N_{\rm dh2}`, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`N_s\times N_{\rm dh2})`:
   [int03] [int04] [int05] [int06]

-  Lines (6+ :math:`N_s\times N_{\rm dh2}`) -
   (5+ :math:`(N_s+6) \times N_{\rm dh2})`: [int07] [int08]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for indicating the double or complex type
   of variational parameters. You can freely give a name of the keyword.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer indicates the double or complex type of
   variational parameters (0: double, 1: complex).

-  [ int03 ], [ int04 ],
   [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int03 ], [ int04 ], [ int05 ] :math:`<` ``Nsite``).

-  [ int06 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   (0 :math:`\leq` [ int06 ] :math:`<` [ int01]).

-  [ int07 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters.
   The value is :math:`(2n+s)\times` [int01] :math:`+t`, where
   :math:`n`, :math:`s` and :math:`t` are given by the following
   relation:

   -  :math:`n`: The number of doublon (holon) around the center site
      (0, 1, 2),

   -  :math:`s`: When the center is doublon (holon), s=0 (1),

   -  :math:`t`: The kind of variational parameters (0, :math:`\cdots`
      [int1]-1).

-  [ int08 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int07] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int08 ] are out of range from the defined values.

DH4 file
~~~~~~~~

This file sets the calculation conditions of 4-site doublon-holon
correlation factors

.. math::

   {\cal P}_{d-h}^{(4)}= \exp \left[ \sum_t \sum_{n=0}^4
   (\alpha_{4nt}^d \sum_{i}\xi_{i4nt}^d+\alpha_{4nt}^h \sum_{i}\xi_{i4nt}^h)\right]

A site number :math:`i`, the four sites around :math:`i` site and the
variational parameters :math:`\alpha_{4nt}^{d(h)}` which have :math:`t`
kinds at each sites are specified. The details of the parameters
:math:`\alpha_{4nt}^{d(h)}` and the operator :math:`\xi_{i4nt}^{d(h)}`
are shown in ref. [Tahara2008_ ]. An example of the file
format is shown as follows.

::

    ====================================
    NDoublonHolon4siteIdx 1
    ComplexType 0
    ====================================
    ====================================
       0     1    3    4   12    0
       1     2    0    5   13    0
     (continue...)
      15    12   14    3   11    0
       0     1
    (continue...)
       9     1

File format
^^^^^^^^^^^

In the following, we define the total number of sites as :math:`N_s` and
variational parameters as :math:`N_{\rm dh4}`, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`N_s\times N_{\rm dh4}`):
   [int03] [int04] [int05] [int06] [int07] [int08]

-  Lines (6+ :math:`N_s\times N_{\rm dh4}`) -
   (5+ :math:`(N_s+10) \times N_{\rm dh4}`): [int09] [int10]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for indicating the double or complex type
   of variational parameters. You can freely give a name of the keyword.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer indicates the double or complex type of
   variational parameters (0: double, 1: complex).

-  [ int03 ], [ int04 ],
   [ int05 ], [ int06 ],
   [ int07 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int03 :math:`], \cdots,  [` int07 ] :math:`<` ``Nsite``).

-  [ int08 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   (0 :math:`\leq` [ int08 ] :math:`<` [ int01]).

-  [ int09 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters.
   The value is :math:`(2n+s)\times` [int01] :math:`+t`, where
   :math:`n`, :math:`s` and :math:`t` are given by the following
   relation:

   -  :math:`n`: The number of doublon (holon) around the center site
      (0, 1, 2, 3, 4),

   -  :math:`s`: When the center is doublon (holon), s=0 (1),

   -  :math:`t`: The kind of variational parameters (0, :math:`\cdots`
      [int1]-1).

-  [ int10 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int09] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when components of variational parameters
   are double counted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int10 ] are out of range from the defined values.


GeneralRBM_PhysLayer file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
In the general RBM correlation factors,

.. math::

   {\cal N}_{\rm General RBM}= \exp \left[ \sum_i a_{i\sigma} n_{i\sigma} \right] \prod_k^{N_{\rm neuronGeneral}} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right]


this file sets the calculation conditions of  :math:`\exp \left[ \sum_i a_{i\sigma} n_{i\sigma} \right]` .
A site index :math:`i`, a spin index :math:`\sigma` and the variational parameters
:math:`a_{i \sigma}` are specified. An example of the file format is shown as
follows.

::

    --------------------
    NRBM_PhysLayerIdx	1
    ComplexType	1
    i s RBM_PhysLayer_Idx
    --------------------
     0	0	 0
     0	1	 0
     1	0	 0
     1	1	 0
     (continue...)
     0    1

File format
^^^^^^^^^^^

In the following, we define the total number of sites as :math:`N_s` and
variational parameters as :math:`N_{v}`, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`2N_s`): [int03] [int04] [int05]

-  Lines (6+ :math:`2N_s` ) -
   (5+  :math:`2N_s` + :math:`N_v`): [int06] [int07]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters :math:`a_{i\sigma}`. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters :math:`a_{i\sigma}`.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for indicating the double or complex type
   of variational parameters :math:`a_{i\sigma}`. You can freely give a name
   of the keyword.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer indicates the double or complex type of
   variational parameters :math:`a_{i\sigma}` (0: double, 1: complex).

-  [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int03 ] :math:`<` ``Nsite``).

-  [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a spin index
   ([int04] = 0 or 1).

-  [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   :math:`v_{ij}` (0 :math:`\leq` [ int05 ] :math:`<` [ int01]).

-  [ int06 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters
   (0 :math:`\leq` [ int06 ] :math:`<` [ int01]).

-  [ int07 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int06] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  This function is a beta version. Please use it carefully. The file format and the implementation may be changed in the future release.

-  Both ``ComplexType=0`` and ``ComplexType=1`` are accepted.  If every active
   variational-parameter definition, including all RBM layer definitions, has
   ``ComplexType=0``, mVMC uses the real-valued VMC path.  If any definition
   has ``ComplexType=1``, mVMC uses the complex-valued path.  Real-valued RBM
   calculations support ``Orbital`` (not ``OrbitalGeneral``/FSZ),
   ``NExUpdatePath=0`` or ``1``, and ``NLanczosMode=0``.  They do not support
   BackFlow or Power Lanczos.  The same dispatch and restrictions apply to
   the ChargeRBM and SpinRBM layer definitions. Orbital-general (FSZ)
   sampling and measurement do not implement the RBM factor, so mVMC rejects
   FSZ with any RBM definition for both real and complex parameters.

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int07 ] are out of range from the defined values.


GeneralRBM_HiddenLayer file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
In the general RBM correlation factors,

.. math::

   {\cal N}_{\rm General RBM}= \exp \left[ \sum_i a_{i\sigma} n_{i\sigma} \right] \prod_k^{N_{\rm neuronGeneral}} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right]


this file sets the calculation conditions of :math:`b_k` in :math:`\prod_k^{N_{\rm neuronGeneral}} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right]`.
A hidden neuron index :math:`k` and the variational parameters
:math:`h_{k}` are specified. An example of the file format is shown as
follows.

::

    --------------------
    NRBM_HiddenLayerIdx	2
    ComplexType	1
    k RBM_HiddenLayer_Idx
    --------------------
     0	0
     1	0
     2	0
     3	0
     (continue...)
     0    1
     1    1

File format
^^^^^^^^^^^

In the following, we define the total number of neurons as :math:`N_{\rm neuronGeneral}` and
variational parameters as :math:`N_{v}`, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`N_{\rm neuronGeneral}`): [int03] [int04]

-  Lines (6+ :math:`N_{\rm neuronGeneral}` ) -
   (5+ :math:`N_{\rm neuronGeneral}` + :math:`N_v`): [int05] [int06]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters :math:`h_{k}`. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters :math:`h_{k}`.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for indicating the double or complex type
   of variational parameters :math:`h_{k}`. You can freely give a name
   of the keyword.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer indicates the double or complex type of
   variational parameters :math:`h_{k}` (0: double, 1: complex).

-  [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a neuron index
   (0 :math:`\leq` [ int03 ] :math:`<` ``NneuronGeneral``).

-  [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   :math:`h_{k}` (0 :math:`\leq` [ int05 ] :math:`<` [ int01]).

-  [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters
   (0 :math:`\leq` [ int06 ] :math:`<` [ int01]).

-  [ int06 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int06] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  This function is a beta version. Please use it carefully. The file format and the implementation may be changed in the future release.

-  Both ``ComplexType=0`` and ``ComplexType=1`` are accepted.  For the
   real-valued RBM capability and its restrictions, see the
   GeneralRBM_PhysLayer file section above.

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int06 ] are out of range from the defined values.


GeneralRBM_PhysHidden file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
In the general RBM correlation factors,

.. math::

   {\cal N}_{\rm General RBM}= \exp \left[ \sum_i a_{i\sigma} n_{i\sigma} \right] \prod_k^{N_{\rm neuronGeneral}} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right]


this file sets the calculation conditions of :math:`W_{i\sigma k}` in :math:`\prod_k^{N_{\rm neuronGeneral}} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right]`.
A site index :math:`i`, a spin index :math:`\sigma`, a hidden neuron index :math:`k` and the variational parameters
:math:`W_{i\sigma k}` are specified. An example of the file format is shown as
follows.

::

    --------------------
    NRBM_HiddenLayerIdx	32
    ComplexType	1
    i s k RBM_PhysHidden_Idx
    --------------------
     0	0   0   0
     0	1   0   1
     1	0   0   2
     1	1   0   3
     2	0   0   4
     2	1   0   5
     (continue...)
     0    1
     1    1
     (continue...)

File format
^^^^^^^^^^^

In the following, we define the total number of sites as :math:`N_s`, the total number of neurons as :math:`N_{\rm neuronGeneral}` and
variational parameters as :math:`N_{v}`.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`2 N_s N_{\rm neuronGeneral}`): [int03] [int04] [int05] [int06]

-  Lines (6+ :math:`2 N_s N_{\rm neuronGeneral}` ) -
   (5+ :math:`2 N_s N_{\rm neuronGeneral}` + :math:`N_v`): [int07] [int08]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters :math:`W_{i \sigma k}`. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters :math:`W_{i \sigma k}`.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for indicating the double or complex type
   of variational parameters :math:`W_{i \sigma k}`. You can freely give a name
   of the keyword.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer indicates the double or complex type of
   variational parameters :math:`W_{i \sigma k}` (0: double, 1: complex).

-  [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int03 ] :math:`<` ``Nsite``).

-  [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a spin index
   ([ int03 ] = 0 or 1  ).

-  [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a neuron index
   (0 :math:`\leq` [ int03 ] :math:`<` ``NneuronGeneral``).

-  [ int06 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   :math:`W_{i \sigma k}` (0 :math:`\leq` [ int05 ] :math:`<` [ int01]).

-  [ int07 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters
   (0 :math:`\leq` [ int06 ] :math:`<` [ int01]).

-  [ int08 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int06] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  This function is a beta version. Please use it carefully. The file format and the implementation may be changed in the future release.

-  Both ``ComplexType=0`` and ``ComplexType=1`` are accepted.  For the
   real-valued RBM capability and its restrictions, see the
   GeneralRBM_PhysLayer file section above.

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int06 ] are out of range from the defined values.

Orbital/OrbitalAntiParallel file (orbitalidx.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file sets the calculation conditions of pair orbitals

.. math::

   |\phi_{\rm pair} \rangle = \left[\sum_{i, j=1}^{N_s}
   f_{ij}c_{i\uparrow}^{\dagger}c_{j\downarrow}^{\dagger} \right]^{N/2}|0 \rangle.


Site numbers :math:`i, j` and the variational parameters :math:`f_{ij}`
are indicated. An example of the file format is shown as follows.

::

    ====================================
    NOrbitalIdx 64
    ComplexType 0
    ====================================
    ====================================
       0     0     0
       0     1     1
       0     2     2
       0     3     3
     (continue...)
      15     9    62
      15    10    63
       0    1
       1    1
    (continue...)
      62    1
      63    1

File format
^^^^^^^^^^^

In the following, we define the total number of sites as :math:`N_s` and
variational parameters as :math:`N_{\rm o}`, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`N_s^2`): [int03] [int04] [int05] [int06]

-  Lines (6+ :math:`N_s^2` )- (5+ :math:`N_s^2+N_{\rm o}`):
   [int06] [int07]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for indicating the double or complex type
   of variational parameters. You can freely give a name of the keyword.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer indicates the double or complex type of
   variational parameters (0: double, 1: complex).

-  [ int03 ], [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int03 ], [ int04 ] :math:`<` ``Nsite``).

-  [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   (0 :math:`\leq` [ int05 ] :math:`<` [ int01]).

-  [ int06 ]

   **Type :** int-type

   **Description :** When the mode of the anti-periodic condition turns
   on (the mode turns on when the value of ``NMPTrans`` in ``ModPara``
   file is negative), the sign of :math:`f_{ij}` is specified by setting
   [ int06 :math:`]=\pm1`. This term can be omitted when the
   mode of the anti-periodic condition is off.

-  [ int07 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters
   (0 :math:`\leq` [ int06 ] :math:`<` [ int01]).

-  [ int08 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int06] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int09 ] are out of range from the defined values.

-  The canonical reader reads the index column of the OptFlag rows but
   assigns the flags in row order. Write the OptFlag rows in index order
   (``0``, ``1``, ...).

-  In the anti-parallel grand-canonical mode (``NGrandCanonical=1`` with
   this file as the only orbital input) the file is read strictly, and every
   check is made before the row is stored:

   * Line 2 gives a positive number of parameters, line 3 gives
     ``ComplexType`` 0 or 1, and :math:`(2N_s)^2` must fit in a signed int.
   * The pair block has exactly :math:`N_s^2` rows, every :math:`(i,j)`
     appears once, and the parameter index is in range. With ``NMPTrans>0``
     a row has three or four integer columns and a fourth column is
     ignored; with ``NMPTrans<0`` four columns are required and the fourth
     must be :math:`\pm1`. Non-integer, out-of-int-range, or extra columns
     are rejected in both cases.
   * The OptFlag block has exactly [ int01 ] rows ``index flag``; every
     index appears once and the flag is 0 or 1. In this mode the rows may be
     given in any order, which is an extension of the grand-canonical
     reader; index order is still recommended.
   * Only blank lines may follow. Blank lines, comments, or surplus rows
     inside the blocks are errors.

OrbitalParallel file
~~~~~~~~~~~~~~~~~~~~

This file sets the calculation conditions of pair orbitals

.. math::

   |\phi_{\rm pair} \rangle = \left[\sum_{i, j=1}^{N_s} \sum_{\sigma}
   f_{i\sigma j\sigma}c_{i\sigma}^{\dagger}c_{j\sigma}^{\dagger} \right]^{N/2}|0 \rangle.

Site numbers :math:`i, j`, the spin index :math:`\sigma` and the
variational parameters :math:`f_{i\sigma j\sigma}` are indicated. The
indexes of :math:`f_{i\sigma j\sigma}` must satisfy the condition
:math:`i < j`, where :math:`\sigma = 0` or :math:`1` and process will
terminate when the condition is broken. An example of the file format is
shown as follows.

::

    ====================================
    NOrbitalIdx 120
    ComplexType 0
    ====================================
    ====================================
       0     1     0
       0     2     1
       0     3     2
     (continue...)
      15    13    118
      15    14    119
       0    1
       1    1
    (continue...)
      118    1
      119    1

File format
^^^^^^^^^^^

In the following, we define the total number of sites as :math:`N_s` and
variational parameters as :math:`N_{\rm o}`, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`N_s*(N_s-1)/2`): [int03] [int04] [int05] [int06]

-  Lines (6+ :math:`N_s*(N_s-1)/2` )-
   (5+ :math:`N_s*(N_s-1)/2+N_{\rm o}`): [int06] [int07]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for indicating the double or complex type
   of variational parameters. You can freely give a name of the keyword.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer indicates the double or complex type of
   variational parameters (0: double, 1: complex).

-  [ int03 ], [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int03 ], [ int04 ] :math:`<` ``Nsite``).

-  [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   (0 :math:`\leq` [ int05 ] :math:`<` [ int01]).

-  [ int06 ]

   **Type :** int-type

   **Description :** When the mode of the anti-periodic condition turns
   on (the mode turns on when the value of ``NMPTrans`` in ``ModPara``
   file is negative), the sign of :math:`f_{ij}` is specified by setting
   [ int06 :math:`]=\pm1`. This term can be omitted when the
   mode of the anti-periodic condition is off.

-  [ int07 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters
   (0 :math:`\leq` [ int06 ] :math:`<` [ int01]).

-  [ int08 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int06] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int09 ] are out of range from the defined values.

OrbitalGeneral file
~~~~~~~~~~~~~~~~~~~

This file sets the calculation conditions of pair orbitals

.. math::

   |\phi_{\rm pair} \rangle = \left[\sum_{i, j=1}^{N_s} \sum_{\sigma_1, \sigma_2}
   f_{i\sigma_1j\sigma_2}c_{i\sigma_1}^{\dagger}c_{j\sigma_2}^{\dagger} \right]^{N/2}|0 \rangle.

Site numbers :math:`i, j`, spin indexes :math:`\sigma_1, \sigma_2` and
the variational parameters :math:`f_{i\sigma_1j\sigma_2}` are indicated.
The indexes of :math:`f_{i\sigma_1j\sigma_2}` must satisfy the condition
:math:`i+\sigma_1 N_s < j+\sigma_2 N_s`, where :math:`\sigma_i = 0` or
:math:`1` and process will terminate when the condition is broken. An
example of the file format is shown as follows.

12.5cm

::

    ====================================
    NOrbitalIdx 255
    ComplexType 0
    ====================================
    ====================================
       0  0  0  1  0
       0  0  1  1  1
     (continue...)
      14  0  15  1  253
      15  0  15  1  254
       0    1
       1    1
    (continue...)
      253   1
      254   1

File format
^^^^^^^^^^^

In the following, we define the total number of sites as :math:`N_s` and
variational parameters as :math:`N_{\rm o}`, respectively. A total
number of variational parameters :math:`N_p` is given by :math:`N_s^2`,
:math:`2 N_s^2 -N_s` in :math:`Sz` conserved and :math:`S_z`
unconserved system, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Line 3: [string02] [int02]

-  Lines 4 - 5: Header

-  Lines 6 - (5+ :math:`N_p`):
   [int03] [int04] [int05] [int06] [int07] [int08]

-  Lines (6+ :math:`N_p`) - (5+ :math:`N_p+N_{\rm o}`): [int09] [int10]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters.

-  [ string02 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for indicating the double or complex type
   of variational parameters. You can freely give a name of the keyword.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer indicates the double or complex type of
   variational parameters (0: double, 1: complex).

-  [ int03 ], [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int03 ], [ int04 ] :math:`<` ``Nsite``).

-  [ int04 ], [ int06 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a spin index (:math:`0:\uparrow`
   spin, :math:`1:\downarrow` spin).

-  [ int07 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   (0 :math:`\leq` [ int07 ] :math:`<` [ int01]).

-  [ int08 ]

   **Type :** int-type

   **Description :** When the mode of the anti-periodic condition turns
   on (the mode turns on when the value of ``NMPTrans`` in ``ModPara``
   file is negative), the sign of :math:`f_{i\sigma_1j\sigma_2}` is
   specified by setting [ int08 :math:`]=\pm1`. This term can
   be omitted when the mode of the anti-periodic condition is off, and
   it is required on every row when the mode is on.

-  [ int09 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of variational parameters
   (0 :math:`\leq` [ int09 ] :math:`<` [ int01]).

-  [ int10 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer to select the target of variational
   parameters indicated at [int09] to be optimized or not (0: not
   optimize, 1: optimize).

User rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int10 ] are out of range from the defined values.

-  In the anti-periodic mode (negative ``NMPTrans``), each pair row is
   validated as it is read, independently of ``NGrandCanonical`` and
   BackFlow, and the program is terminated unless: the row has exactly six
   integer columns (no missing or extra column, no fractional or
   out-of-range value); the site indices are in [0, ``Nsite``); the spins
   are 0 or 1; the parameter index is in [0, [ int01 ]); the sign
   [ int08 ] is :math:`\pm1`;
   :math:`i+\sigma_1 N_s < j+\sigma_2 N_s`; and every pair appears exactly
   once (no duplicated, missing, or blank row). The optimization rows that
   follow must each be exactly two integers [ int09 ] [ int10 ], with every
   [ int09 ] in [0, [ int01 ]) appearing exactly once (in any order) and
   [ int10 ] equal to 0 or 1; only blank lines may follow them. The periodic
   reader (five or six columns) is unchanged.

TransSym file (qptransidx.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file sets the weight and corresponding site numbers of momentum
projection
:math:`{\cal L}_K=\frac{1}{N_s}\sum_{{\boldsymbol R}}e^{i {\boldsymbol K} \cdot{\boldsymbol R} } \hat{T}_{\boldsymbol R}`
and lattice translational projection
:math:`{\cal L}_P=\sum_{\alpha}p_{\alpha} \hat{G}_{\alpha}`. The
patterns of projection are indicated by :math:`(\alpha, {\boldsymbol R})`. We
note that the weight must be equal to :math:`1.0` when the projection is
not done. An example of the file format is shown as follows.

12.5cm

::

    ====================================
    NQPTrans 4
    ====================================
    == TrIdx_TrWeight_and_TrIdx_i_xi  ==
    ====================================
       0  1.000000  0.000000
       1  1.000000  0.000000
       2  1.000000  0.000000
       3  1.000000  0.000000
       0     0    0
     (continue...)
       3    12    1
       3    13    2

File format
^^^^^^^^^^^

In the following, we define the total number of sites as :math:`N_s` and
projection patterns as :math:`N_{\rm TS}`, respectively.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 - (5+ :math:`N_{\rm TS})`: [int02] [double01] [double02]

-  Lines (6+ :math:`N_{\rm TS}`) - (5+ :math:`(N_s+1) \times N_{\rm TS}`):
   [int03] [int04] [int05] [int06]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** Use the keyword ``NQPTrans`` (case-sensitive).

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of projection
   patterns. It must be positive and at least ``abs(NMPTrans)`` from
   ``ModPara``. Only the first ``abs(NMPTrans)`` patterns are used.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving the projection pattern
   :math:`(\alpha, {\boldsymbol R})`
   (0 :math:`\leq` [ int02 ] :math:`<` [ int01]).

-  [ double01 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** The weight
   Real part of :math:`p_{\alpha}\cos ({\boldsymbol K}\cdot {\boldsymbol R})` of the projection
   pattern :math:`(\alpha, {\boldsymbol R})`.

-  [ double02 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** The weight
   Imaginary part of :math:`p_{\alpha}\cos ({\boldsymbol K}\cdot {\boldsymbol R})` of the projection
   pattern :math:`(\alpha, {\boldsymbol R})`.


-  [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving kinds of the projection pattern
   :math:`(\alpha, {\boldsymbol R})`
   (0 :math:`\leq` [ int03 ] :math:`<` [ int01]).

-  [ int04 ], [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int04 ], [ int05 ] :math:`<` ``Nsite``).
   The site number [ int05 ] is given by applying the
   translation and point group transformation indicated by
   [ int03 ] to the site [ int04 ].

-  [ int06 ]

   **Type :** int-type

   **Description :** When the mode of the anti-periodic condition turns
   on (the mode turns on when the value of ``NMPTrans`` in ``ModPara``
   file is negative), the sign of the translational operator is
   specified by setting [ int06 ] :math:`=\pm1`. This term can
   be omitted when the mode of the anti-periodic condition is off.

User rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of projection patterns defined in
   this file.

-  A program is terminated, when [ int02 ] -
   [ int06 ] are out of range from the defined values.

.. _InputParam:

Files to set initial values of variational parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file sets the initial values of variational parameters. The kinds
of variational parameters are specified by setting the following
keywords in ``List`` file (namelist.def):
``InGutzwiller``, ``InJastrow``, ``InSpinJastrow``, ``InDH2``, ``InDH4``, ``InGeneralRBM_PhysLayer``, ``InGeneralRBM_HiddenLayer``, ``InGeneralRBM_PhysHidden``, ``InOrbital``,
``InOrbitalAntiParallel``, ``InOrbitalParallel``,
``InOrbitalGeneral``.
The file format is common and an example of the ``InJastrow`` file is
shown as follows.
For ``InSpinJastrow``, set the second line to the number of spin
Jastrow parameters, for example ``NSpinJastrowIdx``.
For ``InGutzwiller``, ``InJastrow`` and ``InSpinJastrow``, set the imaginary
column to zero. This requirement also applies to the corresponding entries
in a restart file passed to ``vmc.out``. Pair orbitals can still be complex.

::

    ======================
    NJastrowIdx  28
    ======================
    == i_j_JastrowIdx  ===
    ======================
    0 -8.909963465082626488e-02  0.000000000000000000e+00
    1  5.521681211878626955e-02  0.000000000000000000e+00
    (continue...)
    27 -9.017586139930480749e-02  0.000000000000000000e+00

File format
^^^^^^^^^^^

In the following, we define the total number of variational parameters
as :math:`N_v`.

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 - (5+ :math:`N_v`): [int03] [double01] [double02]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of variational
   parameters. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of variational
   parameters.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer setting kinds of variational parameters
   (0 :math:`\leq` [ int02 ] :math:`<` [ int01]).

-  [ double01 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** The real part of the variational parameter
   indicated by [int01].

-  [ double02 ]

   **Type :** double-type

   **Description :** The imaginary part of the variational parameter
   indicated by [int01].

User rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of variational parameters defined in
   this file.

OneBodyG file (greenone.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file determines the target components to calculate and output
one-body Green’s function
:math:`\langle c_{i\sigma_1}^{\dagger}c_{j\sigma_2}\rangle`. An example
of file format is shown as follows.

::

    ===============================
    NCisAjs         24
    ===============================
    ======== Green functions ======
    ===============================
        0     0     0     0
        0     1     0     1
        1     0     1     0
        1     1     1     1
        2     0     2     0
        2     1     2     1
        3     0     3     0
        3     1     3     1
        4     0     4     0
        4     1     4     1
        5     0     5     0
        5     1     5     1
        6     0     6     0
        6     1     6     1
        7     0     7     0
        7     1     7     1
        8     0     8     0
        8     1     8     1
        9     0     9     0
        9     1     9     1
       10     0    10     0
       10     1    10     1
       11     0    11     0
       11     1    11     1

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -: [int02]  [int03]  [int04]  [int05]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of one-body Green’s
   functions. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of one-body Green’s
   functions.

-  [ int02 ], [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int02 ], [ int04 ] :math:`<` ``Nsite``).

-  [ int03 ], [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a spin index,

   0: up-spin,

   1: down-spin.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of one-body Green’s functions defined
   in this file.

-  A program is terminated, when
   [ int02 ]-[ int05 ] are out of
   range from the defined values.

TwoBodyG file (greentwo.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file determines the target components to calculate and output
two-body Green’s function
:math:`\langle c_{i\sigma_1}^{\dagger}c_{j\sigma_2}c_{k\sigma_3}^{\dagger}c_{l\sigma_4}\rangle`.
For Spin, the condition :math:`i=j` and :math:`k=l` must be satisfied.
An example of file format is shown as follows.

::

    =============================================
    NCisAjsCktAltDC        576
    =============================================
    ======== Green functions for Sq AND Nq ======
    =============================================
        0     0     0     0     0     0     0     0
        0     0     0     0     0     1     0     1
        0     0     0     0     1     0     1     0
        0     0     0     0     1     1     1     1
        0     0     0     0     2     0     2     0
        0     0     0     0     2     1     2     1
        0     0     0     0     3     0     3     0
        0     0     0     0     3     1     3     1
        0     0     0     0     4     0     4     0
        0     0     0     0     4     1     4     1
        0     0     0     0     5     0     5     0
        0     0     0     0     5     1     5     1
        0     0     0     0     6     0     6     0
        0     0     0     0     6     1     6     1
        0     0     0     0     7     0     7     0
        0     0     0     0     7     1     7     1
        0     0     0     0     8     0     8     0
        0     0     0     0     8     1     8     1
        0     0     0     0     9     0     9     0
        0     0     0     0     9     1     9     1
        0     0     0     0    10     0    10     0
        0     0     0     0    10     1    10     1
        0     0     0     0    11     0    11     0
        0     0     0     0    11     1    11     1
        0     1     0     1     0     0     0     0
        ...

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -:
   [int02]  [int03]  [int04]  [int05]  [int06]  [int07]  [int08]  [int09]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of two-body Green’s
   functions. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of two-body Green’s
   functions.

-  [ int02 ],
   [ int04 ], [ int06 ],
   [ int08 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving a site index
   (0 :math:`\leq` [ int02 ], [ int04 ], [ int06 ], [ int08 ] :math:`<` ``Nsite``).

-  [ int03 ],
   [ int05 ], [ int07 ],
   [ int09 ]

   **Type :** int-type (blank parameter not allowed)

   | **Description :** An integer giving a spin index,
   | 0: up-spin,
   | 1: down-spin.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is
   different from the total number of two-body Green’s functions defined
   in this file.

-  A program is terminated, when
   [ int02 ]-[ int09 ] are out of
   range from the defined values.


NBodyG file (nbodyg.def)
~~~~~~~~~~~~~~~~~~~~~~~~

This file determines the target components to calculate and output
:math:`N`-body correlation functions
:math:`\langle \prod_{a=1}^{N} c_{i_a\sigma_a}^{\dagger} c_{j_a\tau_a} \rangle`.
An example of file format is shown as follows.

::

    =============================================
    NNBodyG        3
    =============================================
    ======== NBodyG correlation functions =======
    =============================================
        1     0     0     0     0
        2     0     0     0     0     1     1     1     1
        3     0     0     0     0     1     0     1     0     2     1     2     1

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -:
   [N] [i_1] [sigma_1] [j_1] [tau_1] ... [i_N] [sigma_N] [j_N] [tau_N]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of :math:`N`-body
   correlation functions. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving total number of :math:`N`-body
   correlation functions.

-  [ N ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving the order of the correlation
   function. It must be positive.

-  [ i_a ], [ j_a ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** Integers giving site indices
   (0 :math:`\leq` [ i_a ], [ j_a ] :math:`<` ``Nsite``).

-  [ sigma_a ], [ tau_a ]

   **Type :** int-type (blank parameter not allowed)

   | **Description :** Integers giving spin indices,
   | 0: up-spin,
   | 1: down-spin.

Use rules
^^^^^^^^^

-  Headers cannot be omitted.

-  A program is terminated, when [ int01 ] is different from the total
   number of :math:`N`-body correlation functions defined in this file.

-  Each term line must contain exactly :math:`1 + 4N` integers.

-  A program is terminated, when site or spin indices are out of range.

-  In orbital modes that do not allow spin-changing contractions, each
   factor must satisfy :math:`\sigma_a = \tau_a`. Spin-changing factors
   require orbital-general mode or the anti-parallel grand-canonical mode;
   in the latter, terms that change :math:`S^z` are accepted and average to
   zero.

-  This output is supported for physical-quantity calculations with or
   without BackFlow. BackFlow N-body measurement requires complex
   variational parameters and ``NLanczosMode=0``. FSZ BackFlow also
   requires ``reweight=0``; non-FSZ BackFlow accepts ``reweight=1`` and
   applies the measurement reweighting factor to ``NBodyG``.
   No real BackFlow N-body kernel or Lanczos-corrected ``ls_NBodyG``
   output is implemented.

-  With normal ``Orbital`` / ``OrbitalAntiParallel`` BackFlow, every
   factor must conserve spin. ``OrbitalGeneral`` / FSZ accepts
   spin-changing factors only when ``2Sz=-1``.

-  Input order may be any positive integer. After reduction, non-FSZ
   BackFlow dispatches effective order 1 to the one-body kernel and
   rebuilds the complete candidate state for effective order 2 or
   greater. BF-FSZ uses its validated order-1/order-2 dispatch and
   rebuilds higher orders. A genuine effective order of 3 or greater
   costs one full BackFlow Slater/Pfaffian construction per surviving
   component.

-  Output filenames remain ``xxx_NBodyG_%03d.dat``.


AnomalousTerm and AnomalousG files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``AnomalousTerm`` adds pair-creation and pair-annihilation terms to the
grand-canonical Hamiltonian. ``AnomalousG`` selects the corresponding
expectation values in a physical-quantity calculation. The following
Hermitian complex pair and four measurement rows form a complete example.

``anomalousterm.def``:

::

    =============================================
    NAnomalousTerm 2
    =============================================
    ======== type s1 spin1 s2 spin2 Re Im =======
    =============================================
    1 0 0 1 1  3.500000000000000000e-01 -2.000000000000000000e-01
    0 1 1 0 0  3.500000000000000000e-01  2.000000000000000000e-01

``anomalousg.def``:

::

    =============================================
    NAnomalousG 4
    =============================================
    ======== type s1 spin1 s2 spin2 =============
    =============================================
    1 0 0 1 1
    0 1 1 0 0
    1 1 1 0 0
    0 0 0 1 1

File format
^^^^^^^^^^^

-  The count is ``NAnomalousTerm N`` or ``NAnomalousG N`` on line 2.
   ``N`` must be an integer from 0 through ``INT_MAX`` and must equal the
   number of data rows.

-  An ``AnomalousTerm`` row is
   ``type s1 spin1 s2 spin2 Re Im``. An ``AnomalousG`` row omits ``Re Im``.
   Every row must have exactly the documented fields; extra tokens are an
   input error. Hamiltonian coefficients must be finite. Blank lines and
   lines starting with ``#`` after the five header lines are skipped, as in
   HPhi and ``NBodyInterAll``.

-  ``type=1`` denotes :math:`c_{s_1\,\mathrm{spin}_1}^{\dagger} c_{s_2\,\mathrm{spin}_2}^{\dagger}`,
   and ``type=0`` denotes :math:`c_{s_1\,\mathrm{spin}_1} c_{s_2\,\mathrm{spin}_2}`.
   In both cases the second (rightmost)
   operator acts first. Site indices are in ``[0,Nsite)`` and spin indices
   are 0 (up) or 1 (down). Repeating the same fermion operator in one pair
   is forbidden.

Hermiticity and mode restrictions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

-  ``NAnomalousTerm`` must be even. Each adjacent pair must reverse the
   indices, flip ``type``, and complex-conjugate the coefficient. The
   coefficient tolerance is ``1e-12``. Thus, the second row in the example
   is the adjoint of the first; Hermitian partners cannot be separated or
   reordered.

-  The presence of either keyword requires ``NGrandCanonical=1``, including
   an explicit zero count. ``AnomalousTerm`` is accepted in
   ``NVMCCalMode=0`` and 1. ``AnomalousG`` is accepted only in
   ``NVMCCalMode=1``; supplying its keyword in mode 0 is an input error.

-  Grand-canonical sampling covers even particle-number sectors and inherits
   the constraints documented for ``NGrandCanonical``: complex variational
   parameters are required, while real-only GC, RBM, BackFlow, and Lanczos
   paths remain unsupported. With general pairing (``OrbitalGeneral``) any
   spin combination is allowed. With anti-parallel pairing
   (``OrbitalAntiParallel`` / ``Orbital`` alone, ``2Sz=0``) every
   ``AnomalousTerm`` pair with a nonzero coefficient must combine an up and a
   down operator; ``AnomalousG`` rows may use any spins, and same-spin rows
   average to zero.


Twist file (twist.def)
~~~~~~~~~~~~~~~~~~~~~~

This file sets the target components to calculate and output the
Twist operator
:math:`P^{(\alpha)} = \langle \exp ( i 2\pi \sum_{i\sigma} \sum_{\mu=x,y,z} c^{(\alpha)\mu }_{i\sigma } \mu_{i} n_{i\sigma} ) \rangle`.
Position operator :math:`\mu_i` is defined in Lattice definition file (lattice.def).
An example of file format is shown as follows.

::

    --------------------
    NTwist	2
    --------------------
    idx_site_s_x_y_z
    --------------------
    0	0	0	0.0	0.0	0.0
    0	1	0	0.0	0.0	0.0
    0	2	0	0.0	0.0	0.0
    0	3	0	0.0	0.0	0.0
    0	4	0	0.0	0.0	0.0
    0	5	0	0.0	0.0	0.0
    0	0	1	0.3333333333	0.0	0.0
    0	1	1	0.3333333333	0.0	0.0
    0	2	1	0.3333333333	0.0	0.0
    0	3	1	0.3333333333	0.0	0.0
    0	4	1	0.3333333333	0.0	0.0
    0	5	1	0.3333333333	0.0	0.0
    1	0	0	0.3333333333	0.0	0.0
    1	1	0	0.3333333333	0.0	0.0
        …

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: [string01] [int01]

-  Lines 3 - 5: Header

-  Lines 6 -:
   [int02]  [int03]  [int04]  [double01]  [double02]  [double03]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword for total number of Twist operators. You can freely give a name of the keyword.

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving the total number of Twist operators.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :**
   An integer giving a Twist operator index :math:`\alpha`. You can specify it as an integer from 0 to [ int01 ]-1.

-  [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :**
   An integer giving a site index (0 :math:`\leq` [ int03 ] :math:`<` ``Nsite``).

-  [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :**
   An integer giving a spin index,
   0: up-spin,
   1: down-spin.

-  [ double01 ], [ double02 ],
   [ double03 ]

   **Type :** double-type (blank parameter not allowed)

   **Description :** :math:`c^{(\alpha)\mu}_{i\sigma}` for :math:`\mu = x, y, z`, :math:`c^{(\alpha)\mu}_{i\sigma}`. You need to specify the :math:`x` direction component as [ double01 ], the :math:`y` direction component as [ double02 ], and the :math:`z` direction component as [ double03 ].

Use rules
^^^^^^^^^^

-  Headers cannot be omitted.

-  All the combinations of sites and spins must be specified to designate each Twist operator.

Lattice file (lattice.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~

This file defines the position operator :math:`\mu_i` corresponding to site number :math:`i` and the orbital number in the unit cell.
An example of file format is shown as follows.

::

    --------------------
    NLattice  4 4 4 2
    --------------------
    i_x_y_z_orb
    --------------------
    0 0 0 0 0
    1 0 0 0 1
    2 1 0 0 0
    3 1 0 0 1
    4 2 0 0 0
    5 2 0 0 1
        …

File format
^^^^^^^^^^^^

- Line 1: Header

- Line 2: [string01] [int01] [int02]  [int03]  [int04]

- Lines 3 - 5: Header

- Lines 6 -: [int05]  [int06]  [int07]  [int08]  [int09]

Parameters
^^^^^^^^^^

-  [ string01 ]

   **Type :** string-type (blank parameter not allowed)

   **Description :** A keyword name (optional).

-  [ int01 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving the maximum value in the :math:`x` direction for the position operator :math:`\mu`.

-  [ int02 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving the maximum value in the :math:`y` direction for the position operator :math:`\mu`.

-  [ int03 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving the maximum value in the :math:`z` direction for the position operator :math:`\mu`.

-  [ int04 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving the number of orbitals in the unit cell.

-  [ int05 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :**
   An integer giving a site index (0 :math:`\leq` [ int05 ] :math:`<` ``Nsite``).

-  [ int06 ], [ int07 ],
   [ int08 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving the position operator :math:`\mu_i` for site number [ int05 ] in each coordinate direction :math:`\mu = x, y, z`. You can specify the :math:`x, y, z` direction components as 0 or greater and less than [ int01 ], [ int02 ], [ int03 ].

-  [ int09 ]

   **Type :** int-type (blank parameter not allowed)

   **Description :** An integer giving the orbital index in the unit cell corresponding to site number [ int05 ]. You can specify it as an integer from 0 to [ int04 ]-1. This is not a spin index.

Usage rules
^^^^^^^^^^^

The rules for using this file are as follows:

-  Headers cannot be omitted.

-  All the site indices must be specified.

-  Each row specifies the lattice position of one site. Do not repeat
   lattice rows for up and down spins. Spin-dependent twist components
   are specified in twist.def.

-  ``[int01] * [int02] * [int03] * [int04]`` (i.e.
   ``Nx * Ny * Nz * Norb``) should normally equal ``Nsite`` because the
   usual lattice.def form gives one coordinate for each site. If these
   values do not match, the run continues for compatibility but prints a
   warning. In that case, make sure the coordinates and the twist.def
   phases encode the intended geometry.

-  Each site index must appear exactly once. Duplicate or missing
   indices are rejected as input errors.
