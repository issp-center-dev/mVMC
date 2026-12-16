.. include:: ../../bib/ref.txt

.. _HowToExpert:

エキスパートモード入力ファイル書式
==================================

ここではmVMCで使用する詳細入力ファイル(\*def)のフォーマットに関して説明します。
入力ファイルの種別は以下の6つで分類されます。
なお、キーワードの後にある括弧内に記載されているファイル名はvmcdry.outにより作成されるファイル名を表します。

(1) リスト:

    **キーワード指定なし (namelist.def)**: 使用するinput
    fileの名前のリストを書きます。なお、ファイル名は任意に指定することができます。

(2) 基本パラメータ:

    **ModPara (modpara.def)**:
    計算時に必要な基本的なパラメーター(サイトの数、電子数など)を設定します。

    **LocSpin (locspn.def)**: 局在スピンの位置を設定します。

(3) ハミルトニアン:

    電子系の表式で記載されるハミルトニアン

    .. math::

       \begin{aligned}
       {\cal H}&={\cal H}_T+{\cal H}_U+{\cal H}_V+{\cal H}_H+{\cal H}_E+{\cal H}_P+{\cal H}_I,\\
       {\cal H}_T&={-}\sum_{i, j}\sum_{\sigma_1, \sigma_2}t_{ij\sigma_1\sigma_2} c_{i\sigma_1}^{\dagger}c_{j\sigma_2},\\
       {\cal H}_U&=\sum_{i} U_i n_ {i \uparrow}n_{i \downarrow},\\
       {\cal H}_V&=\sum_{i,j} V_{ij}n_ {i}n_{j},\\
       {\cal H}_H&={-}\sum_{i,j}J_{ij}^{\rm Hund} (n_{i\uparrow}n_{j\uparrow}+n_{i\downarrow}n_{j\downarrow}),\\
       {\cal H}_E&=\sum_{i,j}J_{ij}^{\rm Ex} (c_ {i \uparrow}^{\dagger}c_{j\uparrow}c_{j \downarrow}^{\dagger}c_{i  \downarrow}+c_ {i \downarrow}^{\dagger}c_{j\downarrow}c_{j \uparrow}^{\dagger}c_{i  \uparrow}),\\
       {\cal H}_P&=\sum_{i,j}J_{ij}^{\rm Pair} c_ {i \uparrow}^{\dagger}c_{j\uparrow}c_{i \downarrow}^{\dagger}c_{j  \downarrow},\\
       {\cal H}_I&=\sum_{i,j,k,l}\sum_{\sigma_1,\sigma_2, \sigma_3, \sigma_4}
       I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}c_{i\sigma_1}^{\dagger}c_{j\sigma_2}c_{k\sigma_3}^{\dagger}c_{l\sigma_4},
       \end{aligned}


    について設定します。ここで、 :math:`n_{i \sigma}=c_{i\sigma}^{\dagger}c_{i\sigma}` は
    スピン :math:`\sigma` を持つサイト :math:`i` の電子密度演算子を、
    :math:`n_i=n_{i\uparrow}+n_{i\downarrow}` はサイト :math:`i` の電子密度演算子を
    それぞれ表します。
    各ハミルトニアンのパラメータは以下のファイルで指定します。

    **Trans (trans.def)**:
    :math:`{\cal H}_T` 内の :math:`t_{ij\sigma_1\sigma_2}` を指定します。

    **CoulombIntra (coulombintra.def)**:
    :math:`{\cal H}_U` 内の :math:`U_i` を指定します。

    **CoulombInter (coulombinter.def)**:
    :math:`{\cal H}_V` 内の :math:`V_{ij}` を指定します。

    **Hund (hund.def)**:
    :math:`{\cal H}_H` 内の :math:`J_{ij}^{\rm Hund}` を指定します。

    **Exchange (exchange.def)**:
    :math:`{\cal H}_E` 内の :math:`J_{ij}^{\rm Ex}` を指定します。

    **PairHop**:
    :math:`{\cal H}_P` 内の :math:`J_{ij}^{\rm Pair}` を指定します。

    **InterAll**:
    :math:`{\cal H}_I` 内の :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}` を指定します。

    **NBodyInterAll (nbodyinterall.def)**:
    ハミルトニアンに含める可変次数の :math:`N` 体相互作用を指定します。

    **AnomalousTerm (anomalousterm.def)**:
    grand-canonical Hamiltonianのpair生成・消滅項を指定します。

    .. rubric:: t-J模型の指定

    物理的なt-J模型を

    .. math::

       {\cal H}_{tJ} = -\sum_{i,j,\sigma} t_{ij}
       {\tilde c}_{i\sigma}^{\dagger}{\tilde c}_{j\sigma}
       + \sum_{i,j} J_{ij}\left({\boldsymbol S}_i\cdot{\boldsymbol S}_j
       - \frac{1}{4}n_i n_j\right)

    と書く場合、ここで :math:`{\tilde c}` は二重占有を除いた空間での
    演算子を表します。このt-J模型は ``InterAll`` ではなく、 ``Trans``、
    ``CoulombInter``、 ``Hund``、 ``Exchange`` の組み合わせで指定します。
    上記ハミルトニアンの符号規約では、正の物理的な結合 :math:`J_{ij}` に対して

    .. math::

       V_{ij}=-\frac{J_{ij}}{2}, \qquad
       J_{ij}^{\rm Hund}=-\frac{J_{ij}}{2}, \qquad
       J_{ij}^{\rm Ex}=-\frac{J_{ij}}{2}

    を指定します。
    :math:`S_i^z S_j^z = \frac{1}{2}(n_{i\uparrow}n_{j\uparrow}+n_{i\downarrow}n_{j\downarrow})-\frac{1}{4}n_i n_j` なので、
    ``Hund`` と ``Exchange`` に :math:`V_{ij}=-J_{ij}/4` を合わせたものが
    :math:`J_{ij}{\boldsymbol S}_i\cdot{\boldsymbol S}_j` を与え、
    :math:`V_{ij}` の残りの :math:`-J_{ij}/4` が
    :math:`-\frac{1}{4}J_{ij}n_i n_j` を与えます。
    :math:`-\frac{1}{4}n_i n_j` の項を含めないt-J模型では
    :math:`V_{ij}=-J_{ij}/4` を指定します。
    また、t-J用の更新経路は ``modpara.def`` の
    ``NExUpdatePath`` で指定します。現状のt-J更新経路では
    ``BackFlow`` と ``LocSpin`` は非対応です。また、二重占有を許さないため、
    電子数がサイト数を超える入力は使用できません。 ``NExUpdatePath=4`` では
    spin hopping の行き先として少なくとも1つの空サイトが必要なため、
    ``Ncond < Nsite``、または ``2*Nelectron < Nsite`` が必要です。
    ``NExUpdatePath=5`` では ``Ncond <= Nsite``、または
    ``2*Nelectron <= Nsite`` が許されます。

(4) 最適化対象変分パラメータ:

    最適化する変分パラメータを指定します。変分波動関数は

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
       {\cal L}_P&=\sum_{\alpha}p_{\alpha} \hat{G}_{\alpha},
       \end{aligned}

    で与えられます。ここで、
    :math:`\Omega=(\alpha, \beta, \gamma)` はオイラー角、
    :math:`\hat{R}(\Omega)` は回転演算子、
    :math:`P_S(x)` は :math:`S` 次のルジャンドル多項式、
    :math:`{\boldsymbol K}` は全運動量、
    :math:`\hat{T}_{\boldsymbol R}` は並進ベクトル
    :math:`{\boldsymbol R}` に対応する並進演算子、
    :math:`\hat{G}_{\alpha}` は格子の点群演算子、
    :math:`p_\alpha` はパリティをそれぞれ表します。
    Spin Jastrow因子では :math:`m_i=n_{i\uparrow}-n_{i\downarrow}` とします。
    ダブロン・ホロン相関因子に関する詳細は文献 [Tahara2008_ ]の説明を参照してください。
    また、一体部分は実空間のペア関数

    .. math::

       |\phi_{\rm pair} \rangle =
       \left[\sum_{i, j=1}^{N_s} \sum_{\sigma_1, \sigma_2}f_{i\sigma_1j\sigma_2}
       c_{i\sigma_1}^{\dagger}c_{j\sigma_2}^{\dagger} \right]^{N/2}|0 \rangle,

    を用いた波動関数で表されます。ここで :math:`N` は全電子数、
    :math:`N_s` は全サイト数です。
    最適化する変分パラメータは以下のファイルを用いて指定します
    ( :math:`{\cal L}_S` は **ModPara** ファイルでパラメータの指定をします)。

    **Gutzwiller (gutzwilleridx.def)**:
    :math:`{\cal P}_G` のうち、最適化の対象とする変分パラメータ :math:`g_i` を指定します。

    **Jastrow (jastrowidx.def)**:
    :math:`{\cal P}_J` のうち、最適化の対象とする変分パラメータ :math:`v_{ij}` を指定します。

    **SpinJastrow (spinjastrow.def)**:
    :math:`{\cal P}_{SJ}` のうち、最適化の対象とする変分パラメータ :math:`v^s_{ij}` を指定します。

    **BFRange (rangebf.def)**:
    BackFlow 相関で参照する各サイトの近傍リストと距離シェルを指定します。

    **BF (bf.def)**:
    BackFlow 相関のパラメータ group と最適化フラグを指定します。

    **DH2**:
    :math:`{\cal P}_{d-h}^{(2)}` で表される2サイトのダブロン・ホロン相関因子を指定します。

    **DH4**:
    :math:`{\cal P}_{d-h}^{(4)}` で表される4サイトのダブロン・ホロン相関因子を指定します。

    **GeneralRBM_PhysLayer**:
    :math:`{\cal N}_{\rm General RBM}` で表されるRBM相関因子のうち、最適化の対象とする変分パラメータ :math:`a_{i\sigma}` を指定します。

    **GeneralRBM_HiddenLayer**:
    :math:`{\cal N}_{\rm General RBM}` で表されるRBM相関因子のうち、最適化の対象とする変分パラメータ :math:`h_{k}` を指定します。

    **GeneralRBM_PhysHidden**:
    :math:`{\cal N}_{\rm General RBM}` で表されるRBM相関因子のうち、最適化の対象とする変分パラメータ :math:`W_{i\sigma k}` を指定します。

    **Orbital/OrbitalAntiParallel (orbitalidx.def)**:
    スピンが反平行のペア軌道 :math:`|\phi_{\rm pair} \rangle` を設定します。

    **OrbitalParallel**:
    スピンが平行のペア軌道 :math:`|\phi_{\rm pair} \rangle` を設定します。

    **OrbitalGeneral**:
    ペア軌道 :math:`|\phi_{\rm pair} \rangle` を設定します。

    **TransSym (qptransidx.def)**:
    運動量射影 :math:`{\cal L}_K` と格子対称性射影 :math:`{\cal L}_P` に関する指定を行います。

(5) 変分パラメータ初期値:

    変分パラメータに関する初期値を与えます。
    キーワード指定されない場合には :math:`0` が初期値として設定されます。

    **InGutzwiller**:
    :math:`{\cal P}_G` 内の変分パラメータ :math:`g_i` の初期値を設定します。

    **InJastrow**:
    :math:`{\cal P}_J` 内の変分パラメータ :math:`v_{ij}` の初期値を設定します。

    **InSpinJastrow**:
    :math:`{\cal P}_{SJ}` 内の変分パラメータ :math:`v^s_{ij}` の初期値を設定します。

    **InDH2**:
    :math:`{\cal P}_{d-h}^{(2)}` 内の2サイトのダブロン・ホロン相関因子
    :math:`\alpha_{2nt}^{d(h)}` の初期値を設定します。

    **InDH4**:
    :math:`{\cal P}_{d-h}^{(4)}` 内の4サイトのダブロン・ホロン相関因子
    :math:`\alpha_{4nt}^{d(h)}` の初期値を設定します。

    **InGeneralRBM_PhysLayer**:
    :math:`{\cal N}_{\rm General RBM}` で表されるRBM相関因子のうち、最適化の対象とする変分パラメータ :math:`a_{i\sigma}` の初期値を設定します。

    **InGeneralRBM_HiddenLayer**:
    :math:`{\cal N}_{\rm General RBM}` で表されるRBM相関因子のうち、最適化の対象とする変分パラメータ :math:`h_{k}` の初期値を設定します。

    **InGeneralRBM_PhysHidden**:
    :math:`{\cal N}_{\rm General RBM}` で表されるRBM相関因子のうち、最適化の対象とする変分パラメータ :math:`W_{i\sigma k}` の初期値を設定します。

    **InOrbital/InOrbitalAntiParallel**:
    ペア軌道 :math:`|\phi_{\rm pair} \rangle` の :math:`f_{i\uparrow j\downarrow}`
    に関する初期値を設定します。

    **InOrbitalParallel**:
    ペア軌道 :math:`|\phi_{\rm pair} \rangle` の :math:`f_{i\sigma j\sigma}`
    に関する初期値を設定します。

    **InOrbitalGeneral**:
    ペア軌道 :math:`|\phi_{\rm pair} \rangle` の
    :math:`f_{i\sigma j\sigma_1}` に関する初期値を設定します。

(6) 出力:

    **OneBodyG (greenone.def)**:出力する一体Green関数を指定します。

    **TwoBodyG (greentwo.def)**:出力する二体Green関数を指定します。

    **NBodyG (nbodyg.def)**:出力する :math:`N` 体相関関数を指定します。

    **AnomalousG (anomalousg.def)**:grand-canonical modeで出力するpair生成・
    消滅期待値を指定します。

    **Twist (twist.def)**:出力するTwist演算子を指定します。

(7) その他:

    **Lattice (lattice.def)**:サイト番号に対するユニットセル内部座標を含めた格子ベクトルを指定します。Twist演算子計算時に使用されます。

.. _InputFileList:

入力ファイル指定用ファイル(namelist.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

計算で使用する入力ファイル一式を指定します。ファイル形式に関しては、
以下のようなフォーマットをしています。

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

ファイル形式
^^^^^^^^^^^^

[string01] [string02]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (固定)

   **説明 :** キーワードを指定します。

-  [ string02 ]

   **形式 :** string型

   **説明 :** キーワードにひも付けられるファイル名を指定します(任意)。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  キーワードを記載後、半角空白(複数可)を開けた後にファイル名を書きます。ファイル名は自由に設定できます。

-  ファイル読込用キーワードはTable[Table:Defs]により指定します。

-  必ず指定しなければいけないキーワードはModPara, LocSpin, Orbital,
   TransSymです。それ以外のキーワードについては、指定がない場合はデフォルト値が採用されます(変分パラメータについては最適化されず、固定する設定となります)。詳細は各ファイルの説明を参照してください。

-  各キーワードは順不同に記述できます。

-  指定したキーワード、ファイルが存在しない場合はエラー終了します。

-  :math:`\#` で始まる行は読み飛ばされます。


.. list-table::
   :widths: 30 70
   :header-rows: 1

   * - Keywords
     - 対応するファイルの概要
   * - ModPara :math:`^*`
     - 計算用のパラメータを指定します。
   * - LocSpin :math:`^*`
     - 局在・遍歴スピンを指定します。
   * - Trans
     - 一般的な一体相互作用を指定します。
   * - InterAll
     - 一般的な二体相互作用を指定します。
   * - LsTrans
     - 独立Lanczos演算子 :math:`H'` の一体部分を指定します。
   * - LsInterAll
     - 独立Lanczos演算子 :math:`H'` の二体部分を指定します。
   * - NBodyInterAll
     - ハミルトニアンに含める可変次数の :math:`N` 体相互作用を指定します。
   * - AnomalousTerm
     - grand-canonical Hamiltonianのpair生成・消滅項を指定します。
   * - CoulombIntra
     - 内部クーロン相互作用を指定します。
   * - CoulombInter
     - サイト間クーロン相互作用を指定します。
   * - Hund
     - フント結合を指定します。
   * - PairHop
     - ペアホッピング相互作用を指定します。
   * - Exchange
     - 交換相互作用を指定します。
   * - Gutzwiller
     - 最適化するGutzwiller因子を設定します。
   * - Jastrow
     - 最適化する電荷Jastrow因子を指定します。
   * - SpinJastrow
     - 最適化するスピンJastrow因子を指定します。
   * - BFRange
     - BackFlow相関で参照する近傍リストと距離シェルを指定します。
   * - BF
     - BackFlow相関のパラメータgroupと最適化フラグを指定します。
   * - DH2
     - 最適化する2サイトダブロン・ホロン相関因子を指定します。
   * - DH4
     - 最適化する4サイトダブロン・ホロン相関因子を指定します。
   * - GeneralRBM_PhysLayer
     - 一般的なRBM相関因子のうち、最適化する物理層での変分パラメータを指定します。
   * - GeneralRBM_HiddenLayer
     - 一般的なRBM相関因子のうち、最適化する隠れ層での変分パラメータを指定します。
   * - GeneralRBM_PhysHidden
     - 一般的なRBM相関因子のうち、最適化する物理層と隠れ層を繋ぐ変分パラメータを指定します。
   * - Orbital :math:`^*`
     - 反平行のスピンを持つペア軌道因子を指定します。
   * - OrbitalAntiParallel
     - 反平行のスピンを持つペア軌道因子を指定します。
   * - OrbitalParallel
     - 平行のスピンを持つペア軌道因子を指定します。
   * - OrbitalGeneral
     - ペア軌道因子を指定します。
   * - TransSym :math:`^*`
     - 並進・格子対称演算子を設定します。
   * - InUpdateWeight
     - ローカル更新kernelの相対重みを任意指定します。
   * - InGutzwiller
     - Gutzwiller因子の初期値を設定します。
   * - InJastrow
     - 電荷Jastrow因子の初期値を設定します。
   * - InSpinJastrow
     - スピンJastrow因子の初期値を設定します。
   * - InDH2
     - 2サイトダブロン・ホロン相関因子の初期値を設定します。
   * - InDH4
     - 4サイトダブロン・ホロン相関因子の初期値を設定します。
   * - InGeneralRBM_PhysLayer
     - 一般的なRBM相関因子のうち、最適化する物理層での変分パラメータの初期値を設定します。
   * - InGeneralRBM_HiddenLayer
     - 一般的なRBM相関因子のうち、最適化する隠れ層での変分パラメータの初期値を設定します。
   * - InGeneralRBM_PhysHidden
     - 一般的なRBM相関因子のうち、最適化する物理層と隠れ層を繋ぐ変分パラメータの初期値を設定します。
   * - InOrbital
     - ペア軌道因子 :math:`f_{i\uparrow j\downarrow}` の初期値を設定します。
   * - InOrbitalAntiParallel
     - ペア軌道因子 :math:`f_{i\uparrow j\downarrow}` の初期値を設定します。
   * - InOrbitalParallel
     - ペア軌道因子 :math:`f_{i\sigma j\sigma}` の初期値を設定します。
   * - InOrbitalGeneral
     - ペア軌道因子 :math:`f_{i\sigma j\sigma'}` の初期値を設定します。
   * - OneBodyG
     - 出力する一体グリーン関数を指定します。
   * - TwoBodyG
     - 出力する二体グリーン関数を指定します。
   * - NBodyG
     - 出力する :math:`N` 体相関関数 :math:`\langle \prod_{a=1}^{N} c_{i_a\sigma_a}^{\dagger} c_{j_a\tau_a} \rangle` を指定します。
   * - AnomalousG
     - grand-canonical modeで出力するpair生成・消滅期待値を指定します。
   * - Twist
     - 出力するTwist演算子を指定します。
   * - Lattice
     - サイト番号に対するユニットセル内部座標を含めた格子ベクトルを指定します。Twist演算子計算時に使用されます。
   * - PhononOmega, PhononFT, PhononCoeff, EPCoupling, PhononShift, ElePhProj, ElePhProjAux, XiNj, XiXj, PhononHistogram, PhononAnharmonic, OffDiagEPCoupling, InPhononCoeff, InElePhProj
     - 電子–格子結合（Holstein 型・SSH 型）の模型、変分パラメータ、測定する物理量、初期値を指定します。書式は :ref:`electronphonon` を参照してください。

ModParaファイル (modpara.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

| 計算で使用するパラメータを指定します。以下のようなフォーマットをしています。

::

    --------------------
    Model_Parameters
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
    NneuronGeneral 32

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1 - 5行: ヘッダ(何が書かれても問題ありません)。

-  6行: [string01] [string02]

-  7行: [string03] [string04]

-  8行: ヘッダ(何が書かれても問題ありません)

-  9行以降: [string05] [int01] (もしくは[double01])

各項目の対応関係は以下の通りです。

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   アウトプットファイルのヘッダを表すためのキーワード。何を指定しても問題ありません。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   アウトプットファイルのヘッダ。例えば、一体のGreen関数の出力ファイル名が **xxx\_cisajs.dat** として出力されます(xxxに指定した文字が記載)。

-  [ string03 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   最適化された変分パラメータの出力ファイル名のヘッダを表すためのキーワード。何を指定しても問題ありません。

-  [ string04 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   最適化された変分パラメータの出力ファイル名のヘッダ。最適化された変分パラメータが **xxx\_opt.dat** ファイルとして出力されます(xxxに指定した文字が記載)。

-  [ string05 ]

   **形式 :** string型 (固定)

   **説明 :** キーワードの指定を行います。

-  [ int01 ] ([ double01 ] )

   **形式 :** int (double)型 (空白不可)

   **説明 :** キーワードでひも付けられるパラメータを指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  9行目以降ではキーワードを記載後、半角空白(複数可)を開けた後に整数値を書きます。

-  9行目以降では“-”で始まる行は読み込まれません。



キーワード
^^^^^^^^^^

-  ``NVMCCalMode``

   **形式 :** int型 (デフォルト値 = 0)

   **説明 :** [0] 変分パラメータの最適化、[1] 1 体・2
   体のグリーン関数の計算。

-  ``NGrandCanonical``

   **形式 :** int型 (デフォルト値 = 0)

   **説明 :** 1にすると全偶数粒子数sectorをsamplingします。
   grand-canonical pair波動関数は

   .. math::

      |\phi_{\rm GC}\rangle = \exp\Big[\sum_{I,J} f_{IJ}\, c_{I}^{\dagger} c_{J}^{\dagger}\Big]|0\rangle

   で、:math:`f_{IJ}` は ``OrbitalGeneral`` の変分パラメータ
   （:math:`I=(i,\sigma)`）です。:math:`N` 粒子成分は占有orbitalに制限した
   :math:`F_{IJ}=f_{IJ}-f_{JI}` のPfaffianであり、規格化を除いてcanonicalの
   :math:`|\phi_{\rm pair}\rangle` と一致します。粒子数sector間の相対符号は
   この定義に従い、``AnomalousG`` の期待値と ``AnomalousTerm`` のenergy応答の
   符号を決めます。

   軌道入力によって次の2つのpair形式のどちらかになります。

   * 一般pair：``OrbitalGeneral``、または ``OrbitalAntiParallel`` と
     ``OrbitalParallel`` の併用。pairの生成・消滅で :math:`S^z` が変わるため
     ``2Sz=-1`` が必要です。
   * 反平行pair：``OrbitalAntiParallel`` （またはaliasの ``Orbital``）のみ。
     波動関数

     .. math::

        |\phi_{\rm GC}\rangle = \exp\Big[\sum_{i,j} F_{ij}\,
        c_{i\uparrow}^{\dagger} c_{j\downarrow}^{\dagger}\Big]|0\rangle

     は :math:`N_\uparrow=N_\downarrow` の配置にだけ重みを持ち、``2Sz=0`` を
     明示する必要があります（既定値 ``-1`` やその他の値はエラーです）。
     このmodeでは ``2Sz`` 行の値はCの ``int`` の範囲内の10進整数1個に限ります。
     ``0.0`` のような小数表記、非有限値、余剰token、途中で切れた行は、
     整数への変換前にエラーになります。
     :math:`F_{ij}` は符号列を含めた反平行入力のパラメータそのものです。
     同じ状態を ``OrbitalGeneral`` で書くと、:math:`F_{IJ}=f_{IJ}-f_{JI}` が
     各pairを2回数えるため、上下pairは :math:`F_{ij}/2`、同スピンpairは0に
     なります。両形式に同じ数値を入れたものは別の状態です。
     samplerは上下pair 1組の追加・削除と、スピンを変えない電子のhopで
     :math:`N_\uparrow=N_\downarrow` を保ちます。反平行pairのみであることは
     スピン（:math:`S=0`）射影を意味しません。``NSPGaussLeg>=2`` と
     ``NSPStot=0`` でスピン射影を加えられます（後述）。
     Hamiltonianは各項全体で :math:`S^z` を保存する必要があります。
     ``Trans`` はスピンを反転できず、``InterAll`` と ``NBodyInterAll`` の項は
     項全体で :math:`\sum(\sigma_{\rm out}-\sigma_{\rm in})=0` の場合に限り
     スピン反転因子を含められ、``AnomalousTerm`` のpairは上下である必要が
     あります。複数行の和で初めて打ち消す項の簡約は行いません。係数0の行は
     この規則の対象外ですが、indexは検査します。測定入力（``OneBodyG``、
     ``TwoBodyG``、``NBodyG``、``AnomalousG``）は制限せず、:math:`S^z` を
     変える演算子の期待値は0になります。:math:`\langle H^2\rangle` は
     :math:`|E_{\rm loc}|^2` のsample平均です。波動関数が
     :math:`N_\uparrow=N_\downarrow` sector内に振幅0の配置を持たなければ
     :math:`\langle\phi|H^2|\phi\rangle/\langle\phi|\phi\rangle` に一致しますが、
     そのような節を持つ状態では節上の :math:`H|\phi\rangle` の寄与を落とします。

   どちらの形式でも、canonical計算で行うpairパラメータの一様な再スケールは
   粒子数sector間の重みを変えるため行いません。両形式とも複素変分パラメータ、
   ``NExUpdatePath=0``、0でなく
   ``abs(NMPTrans) <= NQPTrans`` を満たす ``NMPTrans``、
   ``NQPOptTrans<=1`` が必要です。一般pairは ``NSPGaussLeg=1`` が必要で、
   反平行pairでは後述のスピン射影も使用できます。RBM、BackFlow、
   OptTrans、UpdateWeight、局在spin、SR-CGは未対応です。Lanczosは
   1 stepの数値安定化estimatorとしてのみ使用できます（``NLanczosEstimatorMode``
   を参照）。

   各量子数射影成分は、逆行列を持つ成分か、Pfaffian が 0 または absolute
   Pfaffian backend の scale-aware な判定で特異・準特異と分類された
   「Pfaffian のみ」の成分かのどちらかとして保持されます。後者では候補振幅と
   パラメータ微分を直接（完全な Pfaffian と余因子展開で）評価します。
   非有限値・引数異常・分解や workspace の失敗があると計算を停止します。
   Pfaffian の計算では ``__FAST_MATH__`` を検出した場合も停止します。
   fast-math による最適化で、射影振幅の和の補償項や NaN・無限大の検査が
   消えることがあるためです。CMake は ``vmc.out`` と試験の C ソースに
   次のオプションを指定します。他のコンパイラでも ``__FAST_MATH__`` の
   定義の有無にかかわらず、同等の指定が必要です。

   - GNU・Clang 系では ``-fno-fast-math -ffp-contract=off`` を使います。
   - Intel classic（icc）では ``-fp-model precise -no-fma`` を使います。
   - Intel LLVM（icx）では ``-fp-model=precise -ffp-contract=off`` を使います。

   計算終了時に
   ``GC component stats: ...`` の1行で各経路の使用回数を出力します。評価できない
   測定 sample は skip せず全 rank を停止し、射影振幅が 0 になる初期配置は
   ``NGCInitNelec`` の変更または ``TransSym`` の重みの確認を求める診断で停止します。

   運動量射影は canonical 計算と同様に、``TransSym`` の先頭
   ``abs(NMPTrans)`` 個のpatternと複素重みを使います。並進 :math:`R` に
   :math:`e^{-iKR}/N_{\rm T}` を与えると全運動量 :math:`K` を選択し、各成分が
   並進先siteのpair関数を評価する規約では
   :math:`\hat T_1|\Psi_K\rangle=e^{-iK}|\Psi_K\rangle` となります。
   並進不変でないpair関数を
   使うと射影は非自明になり、並進成分が0になる配置は Pfaffian-only 成分として
   候補ごとに完全な Pfaffian を評価します。これは正しい処理ですが、逆行列更新より
   遅くなります。``zvo_out`` の :math:`\langle H^2\rangle` は振幅非零の
   配置上の :math:`|E_{\rm loc}|^2` のsample平均です。そのためpair生成項と
   :math:`K\ne0` の真空のような節がある場合、節の寄与だけ
   :math:`\|H\Psi\|^2/\|\Psi\|^2` より小さくなります。

   読み込んだ ``TransSym`` 重みの和が厳密に0の場合、真空と完全充填配置の
   射影振幅は厳密に0になります。これは運動量射影のみ（``NSPGaussLeg=1``）でも、
   スピン射影と併用する場合でも適用されます。この場合は
   ``0 < NGCInitNelec < 2*Nsite`` を満たす偶数を指定してください。
   禁止された境界配置から始めると1回で明示errorになります。
   小さい非零の重み和を0とみなすことはありません。この厳密零の保証は、
   中間粒子数で打ち消しにより生じる節には拡張されません。有限点数の射影重みと
   粒子数sectorの規格化は変更しません。

   反平行pairでは ``NSPGaussLeg=G>=2`` と ``NSPStot=0`` を指定すると、
   canonical計算と同じ :math:`\beta\in[0,\pi]` のGauss-Legendre求積で
   試行状態を全スピン :math:`S=0` へ射影します。

   .. math::

      \Psi(x)=P_{\rm ch}(x)\sum_{g=1}^{G}a_g\,
      {\rm Pf}\big[A(\beta_g)\big|_x\big],\qquad
      a_g=\tfrac12\sin\beta_g\,w_g

   ここで :math:`A(\beta)` は :math:`e^{-i\beta S^y}` で回転したpair行列、
   :math:`x` は全偶数粒子数の :math:`N_\uparrow=N_\downarrow` 配置、
   :math:`P_{\rm ch}` はGutzwiller、Jastrow等のスピンscalarな相関因子です。
   ``NSPGaussLeg=1`` はスピン射影しない状態（:math:`\beta=0`、重み1）です。
   全粒子数sectorで同じ重みを使います。真空の振幅は :math:`\sum_g a_g` で、
   :math:`G` が大きい極限でのみ1に近づき、sectorごとの再規格化は行いません。
   有限の :math:`G` は厳密な射影の近似で、最小点数は課していないため、
   ``NSPGaussLeg`` を増やして収束を確認してください。GC modeでは
   ``NSPGaussLeg`` と ``NSPStot`` も ``2Sz`` と同様にCの ``int`` 範囲の
   10進整数1個に限ります。スピン射影と運動量射影は併用できます。
   :math:`R=|\mathrm{NMPTrans}|` 個の並進と入力重み :math:`w_r` に対して、
   和は :math:`\sum_{r,g}w_r a_g\,{\rm Pf}[A_r(\beta_g)|_x]` になります。
   対応する符号付き ``TransSym`` を使い、周期・反周期境界条件の両方に対応します。
   workspaceの :math:`2GR+5G` はCの ``int`` 範囲に収まる必要があり、
   過大な入力はメモリ確保前にエラーにします。
   :math:`\exp(\sum_{ij}v_{ij}m_im_j)` はスピンscalarでなく固定した全スピンを
   壊すため、``NSPGaussLeg>=2`` では ``SpinJastrow`` をエラーにします。
   一般pairはスピン射影と併用できません。通常GCでは以下の整数
   ``NSPStot=S>0`` にも対応します。GC modeでの
   ``OptTrans`` の禁止も引き続き適用されます。

   **Lanczosを併用しない有限全スピン射影**

   反平行pair、``2Sz=0``、``NSPGaussLeg>=2`` の通常測定・dense SR最適化では、
   整数 ``0 <= NSPStot <= Nsite/2`` （整数除算）を指定できます。
   ``NSPStot`` は :math:`S` であり、:math:`2S` や :math:`S^z` ではありません。
   :math:`S>0` の重みはLegendre多項式 :math:`P_S` を用いた
   :math:`a_g(S)=\frac12\sin\beta_g\,w_g P_S(\cos\beta_g)` です。
   収束極限の生の対状態は、全スピン射影演算子
   :math:`\mathcal{P}_S^2=\mathcal{P}_S` を用いて
   :math:`\mathcal{P}_S|\phi\rangle/(2S+1)` になります。この係数は
   全粒子数sectorに共通のため相対重みを変えません。``NSPGaussLeg=1`` は
   従来どおり非射影で、有限Sの処理を有効にしません。運動量射影および
   PBC/APBCと併用できます。1st stabilized Lanczosも有限Sに対応します。
   後述の ``NLanczosEstimatorMode`` を参照してください。

   配置には少なくとも :math:`2S` 個の一重占有siteが必要で、
   :math:`2S\le N\le2N_{\rm site}-2S` の範囲だけが寄与できます。
   条件を満たさない配置は有限求積でも厳密零にします。このmaskは有限G状態の
   定義の一部であり、丸め誤差だけの補正ではありません。対関数が厳密に反対称なら
   :math:`N/2-S` が偶数であることも必要です。厳密に対称な対関数には
   :math:`S>0` 成分がないため停止します。実際の符号付きparameterを許容誤差なしで
   分類し、小さい非零振幅を切り捨てません。対称性による振幅零でも、
   対称性を破る方向の微分は非零になり得ます。

   **パラメータに依存する節でのSRの制約**

   通常SRは波動関数が非零の配置だけを標本化します。振幅零でもパラメータ微分が
   非零の配置があると、エネルギー勾配と重なり行列への寄与が欠け得ます。
   特に厳密な純triplet初期状態からの制約なしSRは検証済みの対応範囲外です。
   粒子数を変えるHamiltonianでは、エネルギー勾配自体も誤り得ます。
   S=0にも同じ制約があり、コードはこの種の節をすべて自動検出しません。
   制約なしSRにはsinglet成分とtriplet成分を持つ一般の反平行対関数を使い、
   標本化と初期値への依存を確認してください。任意に小さい摂動を加えるだけでは
   十分な標本化を保証できません。固定した純triplet状態の通常測定には対応します。
   エネルギー二乗出力は非零支持内の :math:`|E_{\rm local}|^2` 平均であり、
   節上の :math:`H\Psi` の寄与を含みません。

   明示した ``NGCInitNelec`` は指定Sと対関数の対称性で許される必要があります。
   未指定（または ``-1``）なら通常の既定値に最も近い許容偶数Nを選び、
   等距離なら小さい方を優先します。十分な一重占有を持つ配置を生成し、
   許容Nごとに最大100候補を試します。SR更新で保存配置が振幅零になった場合は、
   再初期化して全warm-upを実施します。有限Sの提案確率は全balanced配置が1/64、
   2対の追加・削除が各1/8、upのみ/downのみのsite間スピン交換が1/8、
   従来の局所moveが39/64です。不可能なmoveはその場に留まります。
   最大SでNが固定され通常hopがすべて禁止される場合にも、スピン交換で移動できます。

   ``NSPGaussLeg`` を増やした収束、粒子数分布、独立seedと初期配置への依存を
   確認してください。:math:`\langle S^2\rangle=S(S+1)` だけでは他Sの混入を
   排除できません。小系の参照では :math:`\|(S^2-S(S+1))\Psi\|/\|\Psi\|`
   と対象外Sへの重みも確認できます。一般の相殺零や混合の遅さは、構造零のmaskだけで
   解消されるものではありません。:math:`S=1` と複数Nを持つ :math:`S=2` の例は
   ``samples/GrandCanonical/FiniteSpin`` にあります。

   実際の未回転対関数が厳密に反対称（:math:`F^T=-F`、純triplet pair）の場合、
   :math:`S=0` 射影は :math:`N=2\pmod 4` の全sectorを消します。
   orbitalの符号を含めたparameter値を更新ごとに検査し、QP和が非有限値でないことを
   確認した後、該当sectorを厳密零として扱います。有限 :math:`G` で対になる求積点の
   打ち消しに残る丸め誤差も除去します。運動量射影との併用にも適用しますが、
   ``NSPGaussLeg=1`` には適用しません。この場合の ``NGCInitNelec`` は4の倍数で、
   射影振幅が非零である必要があります。最適化更新で保存済みの粒子数が禁止された場合は、
   許されるsectorから初期化してwarm-upをやり直します。反対称に近いだけの対関数を
   この対称性へ丸めることはしません。

   S=0スピン射影が有効な通常GCの提案には、反平行pairを2対同時に追加・削除するmove
   （各1/8）と全balanced配置からの一様提案（1/64）を含めます。残り47/64では従来の
   局所moveを使い、各提案固有のMetropolis比で判定します。不可能なmoveはその場に
   とどまります。これにより、禁止された中間粒子数を飛び越えてsector間を移動できます。
   :math:`N\mathbin{\pm}2` のみを使っていた旧版では、初期粒子数に留まったまま
   エラー無しで終了することがありました。このsampling modeの乱数列は変更されています。
   粒子数histogram、自己相関、初期配置依存を確認してください。全配置への提案は
   支持集合への到達可能性を保証しますが、速い混合を保証するものではありません。

   この混合は、:math:`S=0` 射影が有効（``NSPGaussLeg>=2``）な対応範囲内の
   すべての反平行対関数に適用し、厳密に反対称でない場合も含みます。
   ``OrbitalGeneral`` とスピン射影の併用を許可するものではありません。
   2対の追加・削除と一様提案を選ぶ確率は合計17/64です。候補を作れる場合は、
   すべての求積点・並進点で候補のPfaffianを直接評価し、受理時には行列も再構築します。
   候補の電子数を :math:`N` とすると、直接評価は低rank更新ではなく
   1点あたり :math:`O(N^3)` の計算となるため、厳密なtriplet対称性を持たない
   対関数でもsampling stepあたりの費用が増え得ます。大系での性能は未測定なので、
   対象の系で実行時間と粒子数の混合をともに確認してください。
   ``NSPGaussLeg=1`` とcanonical samplingの提案混合・乱数列は変わりません。

   Hamiltonianは :math:`S^z` を保存すればよく、:math:`SU(2)` 対称である
   必要はありません。測定演算子は演算子全体の :math:`S^z` 変化が0でなければ
   期待値0になり、:math:`S^+_iS^-_j` のように因子はスピンを反転しても全体で
   :math:`S^z` を保存する積は評価します。
   :math:`\langle\mathbf S^2\rangle` は出力から
   :math:`\langle S_z^2\rangle+\tfrac12\sum_{ij}\langle
   S^+_iS^-_j+S^-_iS^+_j\rangle` として求められます（``TwoBodyG`` の行
   ``i 0 i 1 j 1 j 0`` と ``i 1 i 0 j 0 j 1``、および ``zvo_out`` の
   :math:`\langle S_z^2\rangle` 列）。:math:`SU(2)` 対称性がない場合は
   :math:`H\Psi` が :math:`\Psi` の支持の外に出ることがあり、
   :math:`\langle H^2\rangle` は前述の支持内平均です。有限 :math:`G` の
   波動関数は独立なFock空間oracleで、厳密な :math:`S=0` 射影への収束は
   4サイト環で検証しています。generator script付きの例は
   ``samples/GrandCanonical/SpinProjection`` にあります。

   負の ``NMPTrans`` は軌道入力の境界符号列を選び、その絶対値が使用する
   ``TransSym`` pattern数です。``NMPTrans`` 自体は Hamiltonian を変更しない
   ため、反周期境界条件（APBC）では次の入力を整合させてください。

   * ``Trans`` 等の Hamiltonian：反周期方向の境界をまたぐ係数に
     境界位相 :math:`-1` を含める（例: 1次元鎖では
     :math:`c_{L}=-c_{0}` に対応して境界bondの係数の符号を反転）。
   * ``OrbitalGeneral``：6列目の符号で :math:`F_{IJ}` に掛かる符号を
     指定する（:math:`F_{IJ}=s_{IJ}f_{k}-s_{JI}f_{k}`、
     :math:`s_{JI}=-s_{IJ}`）。
   * ``OrbitalAntiParallel`` / ``Orbital`` （反平行pair）：全pair行の4列目に
     :math:`F_{ij}` に掛かる符号 :math:`\pm1` を指定する。
   * ``TransSym``：site写像に境界符号を含める。恒等patternは全siteの符号+1で、
     APBCのために恒等写像へ負符号を付ける必要はありません。

   StdFaceで ``2Sz=-1`` と ``phase0=180`` 等を指定すると、境界位相を含む
   ``Trans`` と、pairごとに独立な変分パラメータと境界の符号を持つ
   ``orbitalidxgen.def`` が生成されます。これを使う場合は ``namelist.def``
   の軌道指定を ``OrbitalGeneral`` だけにし（``Orbital`` /
   ``OrbitalParallel`` の行を除き、コメントアウトされた ``OrbitalGeneral``
   の行を有効にする）、``modpara.def`` を ``NGrandCanonical=1``、
   ``2Sz=-1``、``NExUpdatePath=0``、``NSPGaussLeg=1``、``NMPTrans=-1`` に
   置き換え、``OptTrans`` は使いません（``2Sz`` を省略して生成した場合に
   出力される ``NSPGaussLeg=8`` は残さない）。
   ``Ncond`` はGCでは粒子数を拘束しないため、``NGCInitNelec`` と複素の
   初期パラメータを明示してください。StdFaceの既定値 ``NMPTrans=-1`` は
   周期境界の入力にも使われるため、それだけでは物理的なAPBCを意味しません。
   一般のtwist角とBackFlowとの併用には対応していません。恒等写像だけを使う
   4サイト鎖の入力例と変換スクリプトは
   ``samples/GrandCanonical/APBC_chain``、複数並進の例は
   ``samples/GrandCanonical/MomentumProjection`` にあります。

   反平行pairでは、StdFaceを ``2Sz=0``、``phase0=180`` 等、
   ``ComplexType=1`` で実行します。境界位相を含む ``Trans`` と、``Orbital``
   から参照される4列の ``orbitalidx.def`` （行ごとに符号を持つpair表）が
   生成されます。``namelist.def`` の軌道指定は ``Orbital`` （または
   ``OrbitalAntiParallel`` へ改名したもの）だけにして ``OrbitalGeneral`` /
   ``OrbitalParallel`` の行を置かず、``modpara.def`` を ``NGrandCanonical=1``、
   ``2Sz=0``、``NExUpdatePath=0``、``NMPTrans=-1`` とし、``OptTrans`` は
   使いません。StdFaceが ``2Sz=0`` で出力する ``NSPGaussLeg=8`` と
   ``NSPStot=0`` を残すと :math:`S=0` 射影になり、``NSPGaussLeg=1`` では
   射影しない状態になります。``Trans`` の
   境界位相と恒等写像の先頭 ``TransSym`` patternはそのまま使い、軌道header
   が ``ComplexType 1`` であることを確認し、``NGCInitNelec`` と複素の初期
   パラメータを明示してください。一般pair用の :math:`F/2` 変換を反平行の表へ
   適用しないでください。4サイトの反平行入力例は
   ``samples/GrandCanonical/AntiParallel`` にあります。

-  ``NGCInitNelec``

   **形式 :** int型 (デフォルト値 = -1)

   **説明 :** grand-canonical samplingの初期粒子数hintです。``-1`` は
   組込み初期化を選び、明示した奇数値は直下の偶数へ切り下げます。

-  ``NLanczosMode``

   **形式 :** int型 (デフォルト値 = 0)

   **説明 :** [0] 何もしない、[1] Single Lanczos Step
   でエネルギーまで計算、[2] Single Lanczos Step でエネルギー, 1 体・2
   体のグリーン関数まで計算(条件: 1, 2 は ``NVMCCalMode`` =
   1のみ使用可能。)

   ``OrbitalGeneral`` / FSZ、および BackFlow では ``NLanczosMode=1``
   のみ対応します。この場合、Hamiltonian は ``Transfer`` と
   number-operator 型の対角相互作用（``CoulombIntra``,
   ``CoulombInter``, ``Hund``）に限定されます。``NLanczosMode=2``、
   ``NBodyG`` / ``NBodyInterAll`` の Lanczos 補正は未対応です。

-  ``NLanczosStep``

   **形式 :** int型 (デフォルト値 = 1)

   **説明 :** Power-Lanczos計算の次数を指定します。[1] は従来の
   single-step計算および出力を変更せずに使用します。[2] は3次元Krylov
   部分空間で
   :math:`(c_0+c_1\hat{H}+c_2\hat{H}^2)|\psi\rangle`
   を最適化します。

   2nd stepには ``NVMCCalMode=1`` と ``NLanczosMode=1`` が必要です。
   実数または複素数のnon-FSZペア軌道について、次の2つのmodel classに
   対応します。

   * electronic classは ``NExUpdatePath=0`` を使用し、spinを保存する
     ``Transfer`` 項（:math:`\sigma_1=\sigma_2`）とnumber-operator型の
     対角相互作用（``CoulombIntra``, ``CoulombInter``, ``Hund``）に
     対応します。既存のスピン射影・運動量射影を使用できます。
   * pure spin-1/2 classは ``NExUpdatePath=2`` を使用し、
     ``NLocalSpin=Nsite=2*Ne``、``NTransfer=0``、``NQPFull=1`` を
     必須とします。Hamiltonianにはnumber-operator型の対角相互作用と
     ``Exchange`` 項を指定できます。固定 ``2Sz=0`` sectorの
     Heisenberg/XXZ、非一様結合、Ising極限を含みます。

   ``OrbitalGeneral`` / FSZ、BackFlow、RBM、``PairHop``、
   ``InterAll``、``NBodyInterAll``、``NBodyG`` はsampling開始前に
   エラー終了します。``Exchange`` はelectronic classでは未対応、
   ``Transfer`` はpure-spin classでは未対応です。局在spinと遍歴電子の
   mixed系、および ``NQPFull>1`` のpure-spin量子射影も現scope外です。
   2nd stepでは ``reweight=1`` もエラー終了します。reweightは基底
   波動関数のsupport上のweightだけを変え、基底振幅が0の配置を回復できません。
   2nd stepのGreen関数は計算しません。
   Gutzwillerの ``ProjRatio`` 経路は独立ED oracleで値を検証しています。
   非自明な :math:`k=\pi` 運動量射影は、real/complexの独立projected ED
   value oracleで検証しています。real oracleはserial、MPI、OpenMP経路を
   対象とし、complex oracleは現時点でserial経路を対象とします。
   2nd step Lanczos経路の非自明なスピン射影はruntimeおよび構造のsmoke test
   までで、projected EDによる独立な値oracleは現時点ではありません。

   electronic classで ``NQPFull=1`` の場合、:math:`H^3` のlocal powerは
   ``Transfer`` 項に対する
   outer/inner二重loopで評価するため、支配的なoperator数は
   :math:`O(N_{\mathrm{Transfer}}^2)` で増加します。非自明な量子射影
   （``NQPFull>1``）では、射影された :math:`H\,CACA` 行列要素の直接縮約経路に
   もう1段の ``Transfer`` loopが加わります。そのため支配的なoperator数は
   :math:`O(N_{\mathrm{Transfer}}^3)` となり、``GreenFuncN`` の縮約量は
   ``NQPFull`` にも比例します。

   pure-spin classでは、各 ``Exchange`` bondを2つの向き付きspin-exchange
   演算子へ展開します。:math:`H^3` の直接縮約は、深さ1、2、3のactive pathを
   それぞれ2、4、6次の ``GreenFuncN`` で評価します。sampleあたり
   :math:`A` 個の向き付きexchangeがactiveなら、各深さのcall数上限は
   :math:`A`、:math:`A^2`、:math:`A^3` で、深さ3が支配します。
   このclassは現時点で ``NQPFull=1`` のみ対応します。

   したがって、射影により2nd stepの測定時間が大幅に増える場合があります。
   実サイズの計算前に、実計算と同じ ``NSPGaussLeg`` と ``NMPTrans`` を使った
   小さい系で測定し、性能判断には対象Linux/HPC環境のbaselineを使用してください。
   source treeにある非CIの手動probe
   ``test/python/lanczos2_cost_probe.py`` は ``--nspgaussleg`` と
   ``--nmptrans`` のgridを受け取り、JSON出力へ ``NQPFull``、Timer 41、
   Timer 95を記録します。

   local powerまたはmomentの非有限値、不正なoverlap行列、一般化固有値
   solverの失敗、出力エラーを検出すると診断を表示して終了します。
   非有限値のエラー経路を検証する環境変数
   ``MVMC_LANCZOS2_TEST_NONFINITE_SAMPLE`` はテスト専用です。
   ``Testing=ON`` のbuildだけにコンパイルされ、通常の
   ``Testing=OFF`` buildには故障注入コードが含まれません。
   overlap行列が正定値でない場合は、相対対角regularization
   :math:`10^{-12}` を加えて1回だけ再試行し、結果を ``solve_flag`` に
   記録します。

-  ``NLanczosEstimatorMode``

   **形式 :** int型 (デフォルト値 = 0)

   **説明 :** [0] 従来のPower-Lanczos計算、[1] 数値安定化した
   energy/variance estimatorを使用します。[1] はexpert modeで明示的に指定し、
   ``NVMCCalMode=1``、``NLanczosMode=1``、``NLanczosStep=1`` または ``2``
   を必要とします。係数決定用chainと最終energy用chainは独立です。
   canonical計算ではFSZ、BackFlow、RBM、reweight、およびGreen関数は対象外です。
   grand-canonical計算については後述します。
   出力は ``xxx_pl_out_yyy.dat`` のみです。``NVMCSample`` は8以上かつ、
   各blockに2 sample以上が入る4から16までのblock数で割り切れる値とし、
   16の倍数を推奨します。

   正準計算でハミルトニアンを Lanczos 演算子に使う場合（``LsTrans`` と
   ``LsInterAll`` を省略）、第1・第2ステップの両方に次の制限があります。
   電子系では ``Trans`` はスピンを保存する項に限り、``Exchange`` は使えません。
   局在スピンだけの系では ``Exchange`` が使え、``Trans`` の項数は 0 が必要です。
   どちらの系でも ``PairHop``、``InterAll``、``NBodyInterAll``、``NBodyG`` は使えません。

   このestimator modeでは、``NSplitSize`` で定義される各内部MPI groupが、
   係数決定用chainと最終energy用chainをそれぞれ1本ずつ独立に実行します。
   同じgroup内のMPI rankは量子数射影のamplitude評価を分担します。
   ``NVMCSample`` は各chainの長さで、chain数は内部group数（通常は
   ``ceil(MPI_size/NSplitSize)``）です。したがって各stageの総sample数は
   ``NVMCSample * chain数`` です。係数行列は全chainから集約した後に共通の
   一般化固有値問題を1回解き、その共通係数を使う最終chainの統計量も全chainから
   集約します。``NSplitSize=1`` では各MPI rankが独立chainを実行します。
   ``NSplitSize`` を増やすとsample並列を量子数射影並列へ振り替えます。
   group内で ``NQPFull`` を超えるrankの局所射影範囲は空になります。

   ``LsTrans`` または ``LsInterAll`` を指定すると、基底
   :math:`\{\Psi,H'\Psi\}` を使う独立演算子経路を選択します。この経路はさらに
   実変分パラメータ、``NLanczosStep=1``、``NExUpdatePath=0``、physical modeを
   必要とします。物理 :math:`H` と独立 :math:`H'` は ``Trans`` と
   ``InterAll`` の行だけで構成してください。FSZ、BackFlow、RBM、reweight、
   native model coupling、special update、Green関数測定は対象外です。
   ``NQPFull`` はruntime入力値であり、本機能では固定しません。

   ``NGrandCanonical=1`` でこの推定器を使うには、``PFAFFIAN_BLOCKED=OFF``
   （既定値）でビルドしてください。使用できるのは第1ステップのみです。
   ``NLanczosMode=1``、``NLanczosStep=1``、``NLanczosEstimatorMode=1``、
   ``NVMCCalMode=1``、``NExUpdatePath=0``、``reweight=0`` が必要で、従来の
   estimatorを含むそれ以外のLanczos設定は入力読込み時に拒否します。補正状態は
   :math:`|\Phi\rangle=(c_0+c_1\hat H)|\Psi_{\rm GC}\rangle` で、全粒子数に
   共通の1組の係数を使います。粒子数sectorごとの再射影や規格化はしません。
   ``NGrandCanonical`` の両pair形式を、複素パラメータ、grand-canonical計算の
   相関因子と射影（反平行pairではスピン射影と運動量射影、一般pairでは運動量射影）
   とともに使用できます。Hamiltonianはspinを保存するHermiteな ``Trans`` 行、
   ``CoulombIntra``、``CoulombInter``、``Hund`` のみです。``PairHop``、
   ``Exchange``、``InterAll``、``NBodyInterAll``、``AnomalousTerm``、
   ``LsTrans``/``LsInterAll``、``Twist`` と、``NGrandCanonical`` で対象外の機能は
   拒否します。energyはこの :math:`H` の期待値で、``Trans`` に書いた
   :math:`-\mu N` を含みます。最終状態の粒子数momentとhistogramは別fileの
   ``zvo_gc_pl_number_001.dat`` に出力し、``zvo_gc.dat`` は出力しません。
   canonical計算ではこのmodeで ``OneBodyG`` と ``TwoBodyG`` の
   指定を受理したうえで評価しませんが、grand-canonical計算では指定した出力が
   黙って欠けることを防ぐため、要素を1件以上含む ``OneBodyG``、``TwoBodyG``、
   ``TwoBodyGEx``、``NBodyG``、``AnomalousG`` を拒否します。要素0件のfileは
   受理します。

   **有限Sと1st Lanczosの併用**

   反平行pair、``2Sz=0``、``NSPGaussLeg>=2``、整数
   ``0 < NSPStot <= Nsite/2`` に対応し、スピンscalarなGutzwiller/Jastrow因子、
   運動量射影、PBC/APBCを併用できます。``NGrandCanonical`` の構造的選択則は
   基底状態 :math:`\Psi` に適用し、:math:`H\Psi` や最終状態 :math:`\Phi` には
   掛け直しません。基底状態の節にも最終状態の重みが生じ得ます。Hamiltonianに
   要求するのは :math:`S^z` 保存であり、:math:`[H,S^2]=0` は要求・自動検査しません。
   この交換子が零なら、厳密にスピン射影した状態へHを作用させても同じSを保ちます。
   その場合も有限求積は有限Gの近似であり、演算精度を上げても求積誤差は
   消えません。``NSPGaussLeg`` を増やして収束を確認してください。
   有限Sの提案確率はbalanced全配置が1/16、2対同時反転が8/16、片スピンのsite間
   swapが2/16、局所moveが5/16です。不可能なmoveは自己遷移とし、各成分は対称です。
   係数chainと最終chainの両方に適用します。初期Nは基底の支持から選びますが、
   最終chainの提案はその外へも移動できます。明示 ``NGCInitNelec`` は基底の
   選択則を満たす必要があります。S=2・N=4/6の完全な入力例は
   ``samples/GrandCanonical/FiniteSpin/FirstLanczos`` にあります。

   上記のsample数の条件は、各chainの ``NVMCSample`` と各stageの総sample数
   ``NVMCSample * chain数`` の両方に適用します。例えば ``NVMCSample=9`` は
   chainが2本でも拒否し、16の倍数は両方を満たします。有限S以外では配置は粒子数を変える
   対称な提案（確率15/16の局所移動と、確率1/16の全許可配置からの一様な選択）で
   作ります。実際の対関数が厳密に反対称で :math:`S=0` 射影が有効な場合は、
   成分計算の異常を検査した後で :math:`N=2\pmod4` を厳密な零に分類します。
   この場合の提案確率は2対の同時追加・削除が8/16、従来の局所移動が7/16、
   全配置からの一様提案が1/16です。各スピンについて全サイトから異なる2サイトを
   一様に選び、4軌道がすべて空またはすべて占有の場合だけ反転します。それ以外は
   自己遷移とするため、順方向と逆方向の提案確率は等しくなります。
   対称性の証明はパラメータ世代とともに固定し、反対称に近いだけの入力を零へ
   丸めません。この対称性では ``NGCInitNelec`` は4の倍数を指定します
   （``NGrandCanonical`` を参照）。提案規則は振幅が零かどうかに依存しません。

   S=0のGC Lanczosで2対の同時追加・削除を有効にするのは、この厳密な対称性がある
   場合だけです。反対称に近いS=0対関数では既存の乱数列を維持するため、局所移動15/16と
   一様提案1/16の混合を保ちます。この場合、中間の粒子数sectorの重みが小さいために
   局所移動が通りにくく、一様提案の受理率も低くなり得るので、粒子数の混合が遅い
   問題は残ります。スピン射影が有効な通常GCは、このような入力にも2対の同時移動を
   含めます（``NGrandCanonical`` を参照）。GC Lanczosでは独立なseedと異なる
   許可初期粒子数で結果を比較し、warm-upと採取期間を延ばしたときの収束を確認してから
   報告誤差を判断してください。全許可配置への到達可能性は、速い混合を保証しません。

   最終chainの最初の配置だけは、
   :math:`\Phi` がexactまたは数値的に零、あるいは局所energyを作れない場合に
   最大1024回まで引き直し、その試行を標準出力の ``GC Lanczos bootstrap: ...``
   に表示します。それ以降の受理判定や局所energyが浮動小数点精度で解決できない
   場合は、利用可能ならGMP/MPFRによる精密backendを使います。
   ``-DMVMC_GC_REFINEMENT=ON`` は開発libraryを必須にし、``AUTO`` （既定）は
   検出時に有効化、``OFF`` は無効化します。精密化は既に生成したbinary64の行列・
   重み・係数を厳密に取り込み、同じ提案と一様乱数を使います。有限G状態を変更したり、
   乱数を引き直したりはしません。exactに零の候補は棄却します。

   **公開の有限S＋1st Lanczos sampleの実行には、有効な精密backendが必要です。**
   ``-DMVMC_GC_REFINEMENT=ON`` でconfigureし、CMakeの出力に
   ``GC exact-input refinement enabled (MPFR/GMP)`` があることを確認してください。
   GMP/MPFRがない ``AUTO`` はbackendを無効のままにします。そのbuildや ``OFF`` では、
   上記S=2・G=16 sampleは入力自体を受理しますが、final warm-upで ``numeric_zero``
   により停止します。既定seedと変更した8 seedのすべてで確認した挙動です。

   有限Sの最終samplingでは、:math:`\Phi` が零になる配置を頻繁に提案し得ます。
   例えばHがNを保存する場合、 :math:`\Psi` の粒子数の支持外では :math:`H\Psi` と :math:`\Phi` も零です。
   通常のbinary64評価ではその零を確定できるとは限らず、backendなしでの完走を
   期待できません。公開sampleの検証runでは精密化を9088回呼び、うち4882回が
   厳密な零でした。精密化が計算費用の大きな部分を占める場合があります。
   別の例として :math:`K\ne0` の運動量射影では、``TransSym`` の重みの和が
   厳密な零でないと真空・完全充填の振幅が数値的な零となり、その提案時に
   backendなしのrunが停止し得ます（``NGrandCanonical`` を参照）。

   backend無効時は未解決の最終判定で停止しますが、backendがないことだけを理由に
   有限Sの入力を入力検証時に拒否はしません。有効時も精度不足、非有限入力、
   資源上限到達では結果を出力せず停止します。上限はPfaffian行列ごとの要素16384、cache項目数と
   式の項数8192、有理数65536 bit、node呼出し2000000回、MPFR精度4096 bitです。
   大きい入力がこの範囲に収まる保証はありません。該当時は
   ``GC Lanczos refinement failed: ...`` に加え、標準エラーへ
   ``GC Lanczos failure: stage=... chain=... N=... status=...
   amplitude_state=...`` を出力します。節の多い入力は通常GCが完走しても停止し得ます。
   backend無効時は特に注意し、停止したrunをenergy零の測定とせず診断statusを
   確認してください。
   標準出力には係数chainのenergyと最終energyを比べる
   ``GC Lanczos energy check: E_coeff=... E_final=...`` も出力します。
   :math:`E_{\rm coeff}` は係数と同じsampleから選んだ値であり、合否の基準には
   しません。入力例は ``samples/GrandCanonical/FirstLanczos`` にあります。

-  ``NLanczosSupportMode``

   **形式 :** int型 (デフォルト値 = 0)

   **説明 :** 独立なpower-Lanczos support監査の動作を指定します。[0] は
   production用strict modeです。``M02`` と ``M11``、2nd stepではさらに
   ``M03`` と ``M12`` が不一致の場合、または有効sampleが32未満で判定不能の
   場合にLanczos solverの前で停止します。relative differenceが0.5以上で
   scoreが4.5未満の未解決な大差も判定不能とします。reweighting weightが厳密に
   0のsampleは有効sample数から除外します。[1] は明示的なexperimental互換
   modeです。従来のsupport制限estimatorを続行し、監査失敗を
   ``xxx_ls_support_yyy.dat`` に ``biased-diagnostic-only`` と記録します。
   監査の通過は必要条件ですが、全ての高次Krylov supportが完全であることの
   十分条件ではありません。

-  ``DLanczosGuideEps``

   **形式 :** double型 (デフォルト値 = 0.0)

   **説明 :** 従来のPower-Lanczos計算（``NVMCCalMode=1``、
   ``NLanczosMode=1``、``NLanczosStep=1``、``NLanczosEstimatorMode=0``）で、
   sampling重みを
   :math:`q_\varepsilon(x)=|J(x)|^2\max(P(x)^2,\varepsilon A(x)^2)`
   に置き換える実験的機能です。:math:`P=\sum_q a_q` は量子数射影の成分和、
   :math:`A=\sum_q |a_q|` です。0では従来どおり
   :math:`|\psi|^2` でsamplingします。正の値では採否比を
   :math:`q_\varepsilon` で評価し、測定時に各sampleへ
   :math:`|\psi|^2/q_\varepsilon=P^2/\max(P^2,\varepsilon A^2)` を掛けます。
   実変分パラメータで、BackFlow、RBM、reweight、グランドカノニカルを
   使わない場合だけ指定できます。:math:`P=0` のsampleはguide分布の訪問数に
   含め、重み0として局所量の評価から除外し、件数を
   ``xxx_nzguide_yyy.dat`` に記録します。この件数または数値guardによる
   中止件数が非零のbinはLanczos momentの解析に使用できません。
   :math:`\varepsilon` の推奨値は定めていません。

-  ``NDataIdxStart``

   **形式 :** int型 (デフォルト値 = 0)

   **説明 :** 出力ファイルの付加番号。 ``NVMCCalMode`` = 0
   の場合は ``NDataIdxStart`` が出力され、 ``NVMCCalMode`` = 1
   の場合は、 ``NDataIdxStart`` から連番で ``NDataQtySmp`` 個のファイルを出力します。

-  ``NDataQtySmp``

   **形式 :** int型 (デフォルト値 = 1)

   **説明 :** 出力ファイルのセット数。 ``NVMCCalMode`` = 1
   の場合に使用します。

-  ``Nsite``

   **形式 :** int型 (1以上、必須)

   **説明 :** サイト数を指定する整数。

-  ``Nelectron``

   **形式 :** int型 (1以上、必須)

   **説明 :** 電子のペア数(電子数は2 ``Nelectron`` で与えられる)。
   カノニカル計算 (``NGrandCanonical=0``) では ``Nelectron``
   (または ``Ncond`` から求めた値) は1以上である必要があり、
   ``Nelectron <= 0`` は入力エラーとして拒否されます。

-  ``NCond``

   **形式 :** int型 (0以上)

   **説明 :** 伝導電子の数。局在スピンの電子は数えないため、
   純粋なスピン系では0を指定します。2 (``Nsite`` - ``NlocalSpin``)
   を超える値は指定できません。また ``NGrandCanonical=0`` では
   ``NlocalSpin`` + ``Ncond`` が2以上の偶数（電子ペアが1つ以上）である必要があります。

-  ``2Sz``

   **形式 :** int型

   **説明 :** 2 :math:`S_z` の値。電子がペアを組むため,
   2 :math:`S_z` は偶数で指定する必要がある。

-  ``NSPGaussLeg``

   **形式 :** int型 (1以上、デフォルト値 = 8)

   **説明 :**
   スピン量子数射影の :math:`\beta` 積分( :math:`S^y` 回転)のGauss-Legendre求積法の分点数。

-  ``NSPStot``

   **形式 :** int型 (0以上、デフォルト値 = 0)

   **説明 :** スピン量子数。

-  ``NMPTrans``

   **形式 :** 0 以外の整数（必須）

   **説明 :**
   ``NMPTrans`` の絶対値で並進・格子対称性の量子数射影の個数を指定する。負の場合は反周期境界条件を与える。
   TransSymファイルで指定した重みで上から ``abs(NMPTrans)`` 個まで使用する。
   0 は指定できず、``abs(NMPTrans)`` は TransSym の ``NQPTrans`` 以下でなければならない。
   射影を行わない場合は1（反周期の恒等patternでは -1）に設定する必要があります。

-  ``NSROptItrStep``

   **形式 :** int型 (1以上、デフォルト値 = 1000)

   **説明 :** SR
   法で最適化する場合の全ステップ数。 ``NVMCCalMode`` =0の場合のみ使用されます。

-  ``NSROptItrSmp``

   **形式 :** 正の整数（デフォルト値 = 100）

   **説明 :** ``NVMCCalMode=0`` では、最後の ``NSROptItrSmp`` ステップにおける
   各変分パラメータの平均値を最適値とします。``NSROptItrStep < 100`` の場合は、
   ``NSROptItrSmp`` を 1 以上 ``NSROptItrStep`` 以下の値に明示的に設定してください。

-  ``DSROptRedCut``

   **形式 :** double型 (デフォルト値 = 0.001)

   **説明 :** SR
   法安定化因子。手法論文[Tahara2008_ ]の :math:`\varepsilon_{\rm wf}` に対応。

-  ``DSROptStaDel``

   **形式 :** double型 (デフォルト値 = 0.02)

   **説明 :** SR
   法安定化因子。手法論文[Tahara2008_ ]の :math:`\varepsilon` に対応。

-  ``DSROptStepDt``

   **形式 :** double型

   **説明 :**
   SR法で使用する刻み幅。手法論文[Tahara2008_ ]の :math:`\Delta t` に対応。

-  ``NSROptCGMaxIter``

   **形式 :** int型 (デフォルト値 = 0)

   **説明 :** SR-CG法での、CG法の繰り返し回数の上限。
   0以下を指定した場合、最大で :math:`S`
   行列のサイズの数だけ実行するようになります。 ``NSRCG``!=0
   の場合のみ使用されます。

-  ``DSROptCGTol``

   **形式 :** double型 (デフォルト値 = 1.0e-10)

   **説明 :**
   SR-CG法での、CG法の収束判定条件。残差ベクトルの要素の自乗平均平方根がこの値以下になったらCG
   法を終了します。 ``NSRCG``!=0 の場合のみ使用されます。

-  ``NVMCWarmUp``

   **形式 :** int型 (1以上、デフォルト値=10)

   **説明 :** マルコフ連鎖の空回し回数。

-  ``NVMCInterval``

   **形式 :** int型 (1以上、デフォルト値=1)

   **説明 :** サンプル間のステップ間隔。ローカル更新を ``Nsite`` ×
   ``NVMCInterval`` 回行います。

-  ``NVMCSample``

   **形式 :** int型 (1以上、デフォルト値=1000)

   **説明 :** 期待値計算に使用するサンプル数。

-  ``NExUpdatePath``

   **形式 :** int型 (0以上)

   **説明 :** ローカル更新の種類を指定します。
   0: HOPPING、1: EXCHANGE または HOPPING、2: EXCHANGE、
   3: KondoGC用（HOPPING または EXCHANGE/LOCALSPINFLIP）、
   4: tJ用 SPINHOPPING、5: tJ用（EXCHANGE または SPINHOPPING）、
   6: pair hoppingによるdoublon-onlyサンプリング。
   4と5の違いはt-J空間でのローカル更新経路の違いであり、
   :math:`S_z` 保存・非保存の切り替えではありません。スピン量子数の指定は、
   固定 :math:`S_z` 計算では ``2Sz`` などで別途行います。
   t-J用の4と5では ``BackFlow`` と ``LocSpin`` は非対応です。また、
   二重占有を許さないため、電子数が ``Nsite`` を超える入力は使用できません。
   さらに、 ``NExUpdatePath=4`` では spin hopping の行き先として
   少なくとも1つの空サイトが必要なため、 ``Ncond < Nsite``、または
   ``2*Nelectron < Nsite`` が必要です。 ``NExUpdatePath=5`` では
   ``Ncond <= Nsite``、または ``2*Nelectron <= Nsite`` が許されます。
   ``NExUpdatePath=6`` では各サイトの状態を空状態またはdoublon状態、
   すなわち :math:`(n_{\uparrow}, n_{\downarrow})=(0,0)` または
   :math:`(1,1)` に制限します。このモードでは ``0 < Ne < Nsite`` と
   反平行スピンの ``Orbital`` 入力が必要です。現状では ``LocSpin``、
   ``BackFlow``、RBM、``OrbitalGeneral``/FSZ入力には対応していません。

   ``InUpdateWeight`` を指定しない場合、``NExUpdatePath=2`` の従来selectorは
   変更されません。固定 :math:`S_z` または非FSZ計算ではEXCHANGEのみ、
   ``OrbitalGeneral`` かつ ``2Sz=-1`` ではEXCHANGEとLOCALSPINFLIPを等確率で
   選びます。重み付きselectorとPAIRSPINFLIPについては後述の
   ``updateweight.def`` を参照してください。

-  ``RndSeed``

   **形式 :** int型

   **説明 :** 乱数の初期seed。MPI 並列では各計算機に ``RndSeed`` +my
   rank+1 で初期seed が与えられます。

-  ``NSplitSize``

   **形式 :** int型 (1以上、デフォルト値=1)

   **説明 :** 1つの内部MPI並列グループに含まれるMPIプロセス数。
   並列化の対象は計算段階で異なります。

   サンプル生成段階 (``VMCMakeSample*``) では、パラメータ最適化計算と
   物理量計算のどちらでも、量子数射影の添字を ``NQPFull`` 個の分点に
   わたってこのグループ内のプロセスで分割します。ここで
   ``NQPFull = NSPGaussLeg * NMPTrans * NQPOptTrans`` であり、
   ``NQPOptTrans`` は ``OptTrans`` mode を使わない通常時は1です。

   サンプル生成後の主評価段階 (``VMCMainCal*``) では、射影分点ではなく
   モンテカルロサンプル (``NVMCSample``) を同じグループ内のプロセスで
   分割します。各プロセスは担当サンプルについて全ての射影分点を評価
   します。この段階は、パラメータ最適化計算ではSR量の集計、物理量計算
   では物理量の集計に使われます。

   ``NSplitSize`` は1以上である必要があります。全MPIプロセス数が
   ``NSplitSize`` で割り切れない場合、最後のグループが小さくなり
   load imbalance が起こり得ます。直接SRでは ``NStore=0`` と
   ``NStore=1`` のどちらも ``NSplitSize > 1`` に対応しています。
   SR-CG の stored :math:`O` 行列ベクトル積は内部MPI分割に対応していないため、
   ``NSplitSize > 1`` の場合は ``NSRCG=0`` を指定してください。

-  ``OutputDir``

   **形式 :** string型 (空白不可、デフォルト値=output)

   **説明 :** 出力ファイルを書き出すディレクトリ。相対パスは実行時の
   カレントディレクトリを基準とします。存在しない場合は親ディレクトリも
   含めて作成します。出力ファイル名は ``OutputDir``/``CDataFileHead``
   および ``OutputDir``/``CParaFileHead`` の形になります。これらの長さは
   それぞれ191バイト以下である必要があります。
   ``greenr2k`` も ``OutputDir`` のディレクトリから相関関数を読み込み、結果を書き出します。
   ``zvo_gc.dat`` は ``OutputDir`` によらずカレントディレクトリに出力されます。

-  ``NStore``

   **形式 :** int型 (0もしくは1、デフォルト値=1)

   **説明 :**
   期待値 :math:`\langle O_k O_l \rangle` を計算するとき行列-行列積にして高速化するオプション
   (1で機能On、モンテカルロサンプリング数に応じてメモリの消費が増大します [3]_)。
   直接SR (``NSRCG=0``) では ``NSplitSize > 1`` と併用できます。

-  ``NSRCG``

   **形式 :** int型 (0、1もしくは2、デフォルト値=0)

   **説明 :** SR法で連立一次方程式 :math:`Sx=g`
   を解くときに、 :math:`S`
   を陽に構築せずに解くことでメモリを削減する [4]_ オプション[NeuscammanUmrigarChan_ ](1で機能On,
   2は ``useDiagScale`` の対角スケーリング付きで機能On,
   ``NStore`` は1に固定されます)。これ以外の値は入力エラーとして拒否されます。
   ``NSRCG`` は ``NSplitSize > 1`` と併用できません。
   この制限は内部MPI分割に固有のものです。 ``NSplitSize=1`` の場合、SR-CG は従来通り
   stored :math:`O` 経路を内部で使用します。

-  ``useDiagScale``

   **形式 :** int型 (0もしくは1、デフォルト値=0)

   **説明 :** SR法での連立一次方程式 :math:`Sx=g` をCG法により解く際に、 Point Jacobi法 (:math:`S` 行列の対角スケーリング)による前処理付きCG法を使用するオプション(1で機能ON, ``NSRCG=1`` である必要がある)。

   ``NSRCG=2`` を指定した場合も受理され、内部では
   ``NSRCG=1`` かつ ``useDiagScale=1`` として扱われます。

-  ``NSRCGFallback``

   **形式 :** int型 (0もしくは1、デフォルト値=0)

   **説明 :** 選択されたSR-CGソルバが収束しない、または数値不安定になった場合に、
   もう一方のSR-CGソルバで再試行するオプション(0で無効、1で有効)。
   通常CGはDiagScale-CGへ、DiagScale-CGは通常CGへフォールバックします。

-  ``NSRCGAbortOnFail``

   **形式 :** int型 (0もしくは1、デフォルト値=1)

   **説明 :** SR-CGが、必要ならフォールバックも試した後で失敗した場合に
   計算を終了するオプション(0で警告を出して近似解で継続、1で終了)。

   デフォルトは ``NSRCGFallback=0`` かつ ``NSRCGAbortOnFail=1`` です。
   この設定では、SR-CGが収束しない、または数値不安定になった場合に、
   入力または数値条件の失敗として計算を終了します。
   overlap行列の統計ノイズが大きい、または条件が悪い場合は、
   ``NVMCSample`` を増やす、SR-CGの収束判定値や反復回数上限を調整する、
   あるいは ``useDiagScale`` を有効にすることを検討してください。
   ``useDiagScale=1`` はPoint Jacobi前処理付きCGを選択します。
   収束性の改善に有効な場合があります。

-  ``RescaleSmat``

   **形式 :** int型 (0もしくは1、デフォルト値=0)

   **説明 :** SR-CGで :math:`Sx=g` を解く前に、Slater関連ブロックを
   リスケーリングするオプション(1で機能ON)。
   ``RescaleSmat=1`` を使う場合は ``NSRCG=1`` が必要です
   (リスケーリングはSR-CG経路でのみ適用されます)。
   ``ModPara`` でのSR-CGの典型設定は次の通りです。

   ::

       NSRCG = 1
       useDiagScale = 1
       RescaleSmat = 1

-  ``NneuronGeneral``

   **形式 :** int型 (デフォルト値=0)

   **説明 :** RBMの隠れ層にあるニューロン数 :math:`N_{\rm General RBM}` を指定する整数。

-  ``DPhononSigma``

   **形式 :** double型 (デフォルト値=1.5)

   **説明 :** 電子–格子結合の計算で、振動子の座標を更新するときの提案の幅。
   ``PhononOmega`` を指定したときだけ使われます。詳細は :ref:`electronphonon` を参照してください。

UpdateWeight指定ファイル(updateweight.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``NExUpdatePath=2`` で用いるローカル更新kernelの相対重みを指定する任意入力です。
``namelist.def`` へ ``InUpdateWeight updateweight.def`` を追加すると有効になります。
ファイルを指定しない場合、従来のselector、乱数消費順、``zvo_time`` の列構成を
そのまま維持します。

::

    ================================
    NUpdateWeight 3
    ================================
    ========UpdateType Weight=======
    ================================
    Exchange          1.0
    LocalSpinFlip     1.0
    PairSpinFlip      1.0

2行目にdata行数を書き、6行目以降にkernel名と有限・非負の重みを指定します。
行順は任意で、省略した対応済みkernelの重みは0です。重複名、未知の名前、余分な列、
正でない重み合計、またはpath 2以外での使用はエラー終了します。重みは内部で正規化し、
入力読込時に表示します。

``LocalSpinFlip`` には ``OrbitalGeneral`` と ``2Sz=-1`` が必要です。
この重みを0にすると、up-spin数のparityを意図的に保存します。宣言した固定parity
sectorだけをsampleする場合には正しい設定です。target分布が両parity sectorに
nonzero weightを持つ場合、``LocalSpinFlip`` の正の重みは必要条件であり、実際に
acceptされたlocal-spin-flipも確認する必要があります。proposal重みが正であること
だけではergodicityを保証しません。

このファイルを有効にすると、正の重みを持つkernelが1個だけでもkernel選択ごとに
乱数を1個消費します。したがって、選ばれるkernel列が同じでもweighted runの乱数列は
legacy runと一致しません。乱数消費順の互換性を保証するのは ``InUpdateWeight`` を
省略した場合だけです。

``PairSpinFlip`` は、初期spinが同じ2個の異なる局在spinを同時に反転します。さらに
``Ncond=0``、``NLocalSpin=Nsite``、全siteで ``LocSpin=1`` を要求します。初期spinが
逆向きのpairは棄却proposalとして数え、現在stateに応じた重みの再正規化は行いません。
これによりproposal確率をstate非依存かつ逆更新と対称に保ちます。このファイルが
有効な場合、PAIRSPINFLIPのproposal数とacceptanceを ``zvo_time`` 末尾へ追記します。

LocSpin指定ファイル(locspn.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

局在スピンを指定します。以下のようなフォーマットをしています。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降: [int02] [int03]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** 局在スピンの総数を示すキーワード(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 局在スピンの総数を指定する整数。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int03 ]

   **形式 :** int型 (空白不可)

   | **説明 :** 遍歴電子か局在スピンかを指定する整数(0: 遍歴電子, 1:
     局在スピン)。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と [ int03 ] で指定される局在電子数の総数が異なる場合はエラー終了します。

-  [ int02 ] の総数が全サイト数と異なる場合はエラー終了します。

-  [ int02 ] が全サイト数以上もしくは負の値をとる場合はエラー終了します。

Trans指定ファイル(trans.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``Trans`` または ``InterAll`` の係数の虚部が非ゼロの場合、軌道定義で
``ComplexType 1`` を指定してください。実数のペア振幅を使う場合は、
その虚部をゼロに設定できます。
一般軌道の BackFlow は ``NLanczosMode=0`` なら実数軌道でも複素局所エネルギーを評価できます。

一般的な一体相互作用をハミルトニアンに付け加え、ハミルトニアン中の相互作用パラメータ :math:`t_{ij\sigma_1\sigma2}` を指定します。付け加える項は以下で与えられます。

.. math::

   \begin{aligned}
   {\cal H}_T =-\sum_{ij\sigma_1\sigma_2} t_{ij\sigma_1\sigma_2}c_{i\sigma_1}^{\dagger}c_{j\sigma_2}\end{aligned}

以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降: [int02]  [int03]  [int04]  [int05]  [double01]  [double02]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** 定義するパラメータの総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 定義するパラメータの総数を指定します。

-  [ int02 ], [ int04 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int03 ], [ int05 ]

   **形式 :** int型 (空白不可)

   | **説明 :** スピンを指定する整数。
   | 0: アップスピン
   | 1: ダウンスピン
   | を選択することが出来ます。

-  [ double01 ]

   **形式 :** double型 (空白不可)

   **説明 :** :math:`t_{ij\sigma_1\sigma_2}` の実部を指定します。

-  [ double02 ]

   **形式 :** double型 (空白不可)

   **説明 :** :math:`t_{ij\sigma_1\sigma_2}` の虚部を指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  空行は許されません。

-  [ int01 ] と定義されているTrasferの総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int05 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

-  Hamiltonianがエルミートという制限から :math:`t_{ij\sigma_1\sigma_2}=t_{ji\sigma_2\sigma_1}^{\dagger}` の関係を満たす必要があります。

InterAll指定ファイル
~~~~~~~~~~~~~~~~~~~~

一般的な二体相互作用をハミルトニアンに付け加え、ハミルトニアン中の相互作用パラメータを指定します。
付け加える項は以下で与えられます。

.. math::

   {\cal H}_{I}=\sum_{i,j,k,l}\sum_{\sigma_1,\sigma_2, \sigma_3, \sigma_4}
   I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}c_{i\sigma_1}^{\dagger}c_{j\sigma_2}c_{k\sigma_3}^{\dagger}c_{l\sigma_4}

以下にファイル例を記載します。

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
    …

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降:
   [int02] [int03] [int04] [int05] [int06] [int07] [int08] [int09] [double01] [double02]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** 二体相互作用の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 二体相互作用の総数を指定します。

-  [ int02 ], [ int04 ],
   [ int06 ], [ int08 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int03 ], [ int05 ],
   [ int07 ], [ int09 ]

   **形式 :** int型 (空白不可)

   **説明 :** スピンを指定する整数。

   0: アップスピン

   1: ダウンスピン

   を選択することが出来ます。

-  [ double01 ]

   **形式 :** double型 (空白不可)

   **説明 :**
   :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}` の実部を指定します。

-  [ double02 ]

   **形式 :** double型 (空白不可)

   **説明 :**
   :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}` の虚部を指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  ハミルトニアンがエルミートという制限から :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}=I_{lkji\sigma_4\sigma_3\sigma_2\sigma_1}^{\dagger}` の関係を満たす必要があります。

-  [ int01 ] と定義されているInterAllの総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int09 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

-  反平行grand-canonical modeでは、:math:`\sigma_1-\sigma_2+\sigma_3-\sigma_4=0`
   の場合に限り項がスピン反転因子を含められます。係数が0でない項で
   :math:`S^z` を変えるものはエラー終了します。

独立Lanczos演算子指定ファイル(lstrans.def, lsinterall.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``LsTrans`` と ``LsInterAll`` は、物理Hamiltonianとは独立な演算子 :math:`H'` を
定義します。ファイル形式と符号規約は ``Trans`` と ``InterAll`` と同じです。
``LsTrans`` の1行は :math:`-t c^\dagger c`、``LsInterAll`` の1行は記載した
CACA順で作用します。どちらか一方は省略できますが、両者を合わせた演算子は非空、
実係数、Hermitianで、粒子数と :math:`S_z` を保存する必要があります。mVMCは
行ごとの有限性・index・sector条件を検査し、Hermitian closureは入力生成側の責務です。

NBodyInterAll指定ファイル(nbodyinterall.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

可変次数の :math:`N` 体相互作用をハミルトニアンに付け加えます。付け加える項は以下で与えられます。

.. math::

   {\cal H}_{N} =
   \sum_{\alpha} V_{\alpha}
   \prod_{a=1}^{N_{\alpha}}
   c_{i_{\alpha a}\sigma_{\alpha a}}^{\dagger}
   c_{j_{\alpha a}\tau_{\alpha a}}

各データ行に書かれた因子の順序が演算子の順序として使われます。エルミート共役項は自動生成されないため、
目的のハミルトニアンに必要な項はすべて入力ファイルで指定してください。

::

    =============================================
    NNBodyInterAll   3
    =============================================
    ======== NBodyInterAll interactions =========
    =============================================
        1     0     0     2     0    0.37    0.21
        2     0     0     2     0     5     1     1     1   -0.28    0.16
        3     0     0     2     0     1     0     3     0     5     1     1     1    0.22   -0.17

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降:
   [N] [i_1] [sigma_1] [j_1] [tau_1] ... [i_N] [sigma_N] [j_N] [tau_N] [double01] [double02]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** :math:`N` 体ハミルトニアン項の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** :math:`N` 体ハミルトニアン項の総数を指定します。

-  [ N ]

   **形式 :** int型 (空白不可)

   **説明 :** 相互作用項の次数を指定します。正の整数である必要があります。

-  [ i_a ], [ j_a ]

   **形式 :** int型 (空白不可)

   **説明 :** サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ sigma_a ], [ tau_a ]

   **形式 :** int型 (空白不可)

   | **説明 :** スピンを指定する整数。
   | 0: アップスピン
   | 1: ダウンスピン。

-  [ double01 ], [ double02 ]

   **形式 :** double型 (空白不可)

   **説明 :** 相互作用係数の実部と虚部を指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  各成分行は :math:`1 + 4N + 2` 個のフィールドを持つ必要があります。

-  [ int01 ] と定義されている :math:`N` 体ハミルトニアン項の総数が異なる場合はエラー終了します。

-  サイト番号またはスピン番号に範囲外の整数を指定した場合、または係数が非有限値の場合はエラー終了します。

-  スピンを変える因子 :math:`\sigma_a \neq \tau_a` は orbital-general モード、
   または項全体で :math:`S^z` を保存する（:math:`\sum_a(\sigma_a-\tau_a)=0`）
   反平行grand-canonical mode（``NGrandCanonical`` を参照）でのみ指定できます。
   それ以外のモードでは各因子が :math:`\sigma_a = \tau_a` を満たす必要があります。

-  ``NBodyInterAll`` は通常のエネルギー出力へ寄与し、相互作用専用の出力ファイルは生成しません。

-  real local-energy kernel と :math:`N` 体 Lanczos 補正は未実装です。
   このため ``NBodyInterAll`` を使う場合は複素変分パラメータが必要で、
   ``NLanczosMode`` は 0 とする必要があります。

-  BackFlow では任意の正の入力次数を使用できます。通常の ``Orbital`` /
   ``OrbitalAntiParallel`` 形式では全因子がスピンを保存する必要があります。
   ``OrbitalGeneral`` / FSZ でスピンを変える因子を使用できるのは
   ``2Sz=-1`` の場合だけです。

-  代数的な縮約後、non-FSZ BackFlow は実効次数1をone-body kernelへdispatchし、
   実効次数2以上ではcandidateのBackFlow Slater/Pfaffian状態を完全に再構築します。
   BF-FSZは検証済みの次数1/2 dispatchを使用し、それより高い次数を再構築します。
   したがって真正な実効次数3以上では、残った各項ごとにBackFlow
   Slater/Pfaffianを完全構築する計算量が必要です。

-  native の ``PairHop``、``Exchange``、``InterAll`` 入力は、通常の
   ``Orbital`` / ``OrbitalAntiParallel`` 形式でも ``OrbitalGeneral`` / FSZ でも
   BackFlow 用の二体 Green 関数で評価されます。``NBodyInterAll`` が必要なのは
   3 次以上の項だけです。FSZ BackFlowと ``reweight=1`` の併用は
   エラー終了します。非FSZのBackFlowはBackFlowなしの測定と同じ
   reweighting factorを使います。

CoulombIntra指定ファイル(coulombintra.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

オンサイトクーロン相互作用をハミルトニアンに付け加えます。付け加える項は以下で与えられます。

.. math::

   {\cal H}_U =\sum_{i}U_i n_ {i \uparrow}n_{i \downarrow}

以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降: [int02] [double01]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   オンサイトクーロン相互作用の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** オンサイトクーロン相互作用の総数を指定します。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ double01 ]

   **形式 :** double型 (空白不可)

   **説明 :** :math:`U_i` を指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されているオンサイトクーロン相互作用の総数が異なる場合はエラー終了します。

-  [ int02 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

CoulombInter指定ファイル(coulombiter.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

サイト間クーロン相互作用をハミルトニアンに付け加えます。付け加える項は以下で与えられます。

.. math::

   {\cal H}_V = \sum_{i,j}V_{ij} n_ {i}n_{j}

以下にファイル例を記載します。

::

    ======================
    NCoulombInter 12
    ======================
    ========CoulombInter ======
    ======================
        0     1         1.500000000000000
        0     3         1.500000000000000
        1     2         1.500000000000000
        1     4         1.500000000000000
        2     0         1.500000000000000
        2     5         1.500000000000000
        3     4         1.500000000000000
        3     0         1.500000000000000
        4     5         1.500000000000000
        4     1         1.500000000000000
        5     3         1.500000000000000
        5     2         1.500000000000000

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降: [int02] [int03] [double01]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   サイト間クーロン相互作用の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** サイト間クーロン相互作用の総数を指定します。

-  [ int02 ], [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ double01 ]

   **形式 :** double型 (空白不可)

   **説明 :** :math:`V_{ij}` を指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されているオフサイトクーロン相互作用の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int03 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

Hund指定ファイル(hund.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~

Hundカップリングをハミルトニアンに付け加えます。付け加える項は以下で与えられます。

.. math::

   {\cal H}_H =-\sum_{i,j}J_{ij}^{\rm Hund} (n_{i\uparrow}n_{j\uparrow}+n_{i\downarrow}n_{j\downarrow})

以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降: [int02] [int03] [double01]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** Hundカップリングの総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** Hundカップリングの総数を指定します。

-  [ int02 ], [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ double01 ]

   **形式 :** double型 (空白不可)

   **説明 :** :math:`J_{ij}^{\rm Hund}` を指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されているHundカップリングの総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int03 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

PairHop指定ファイル
~~~~~~~~~~~~~~~~~~~

PairHopカップリングをハミルトニアンに付け加えます。付け加える項は以下で与えられます。

.. math::

   {\cal H}_P=\sum_{i,j}J_{ij}^{\rm Pair}
   (c_ {i \uparrow}^{\dagger}c_{j\uparrow}c_{i \downarrow}^{\dagger}c_{j  \downarrow}
   +c_{j \downarrow}^{\dagger}c_{i  \downarrow}c_ {j \uparrow}^{\dagger}c_{i\uparrow})

以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降: [int02] [int03] [double01]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   PairHopカップリングの総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** PairHopカップリングの総数を指定します。

-  [ int02 ], [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ double01 ]

   **形式 :** double型 (空白不可)

   **説明 :** :math:`J_{ij}^{\rm Pair}` を指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されているPairHopカップリングの総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int03 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

Exchange指定ファイル (exchange.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Exchangeカップリングをハミルトニアンに付け加えます。 電子系,スピン系の両方の場合に

.. math::

   {\cal H}_E  =\sum_{i,j}J_{ij}^{\rm Ex}
   (c_ {i \uparrow}^{\dagger}c_{j\uparrow}c_{j \downarrow}^{\dagger}c_{i  \downarrow}
   +c_ {i \downarrow}^{\dagger}c_{j\downarrow}c_{j \uparrow}^{\dagger}c_{i  \uparrow})

が付け加えられます(スピン系の場合にHPhiとは定義が異なりますので注意してください)。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降: [int02] [int03] [double01]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   Exchangeカップリングの総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** Exchangeカップリングの総数を指定します。

-  [ int02 ], [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ double01 ]

   **形式 :** double型 (空白不可)

   **説明 :** :math:`J_{ij}^{\rm Ex}` を指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されているExchangeカップリングの総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int03 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

Gutzwiller指定ファイル(gutzwiller.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Gutzwiller因子

.. math::

   {\cal P}_G=\exp\left[ \sum_i g_i n_{i\uparrow} n_{i\downarrow} \right]

の設定を行います。指定するパラメータはサイト番号 :math:`i` と :math:`g_i` の変分パラメータの番号です。
以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、 :math:`N_g` は変分パラメータの種類の数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_s`)行: [int03] [int04]

-  (6+ :math:`N_s`) - (5+ :math:`N_s` + :math:`N_g`)行：[int05] [int06]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`g_i` の変分パラメータの種類の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** :math:`g_i` の変分パラメータの種類の総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`g_i` の変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   Gutzwiller パラメータ :math:`g_i` は実数に限られるため ``0`` を指定します。
   ペア軌道が複素数の場合も、この因子に 0 以外を指定すると入力エラーになります。

-  [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int04 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`g_i` の変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`g_i` の変分パラメータの種類を表します(最適化有無の設定用)。0以上[int01]未満で指定します。

-  [ int06 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int05]で指定した :math:`g_i` の変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int06 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

Jastrow指定ファイル(jastrow.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Jastrow因子

.. math:: {\cal P}_J=\exp\left[\frac{1}{2} \sum_{i\neq j} v_{ij} (n_i-1) (n_j-1)\right]


の設定を行います。指定するパラメータはサイト番号 :math:`i, j` と :math:`v_{ij}` の変分パラメータの番号です。以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、 :math:`N_j` は変分パラメータの種類の数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_s\times (N_s-1)`) 行: [int03] [int04] [int05]

-  (6+ :math:`N_s\times (N_s-1)` ) -
   (5+ :math:`N_s\times (N_s-1)` + :math:`N_j`)行：[int06] [int07]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`v_{ij}` の変分パラメータの種類の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** :math:`v_{ij}` の変分パラメータの種類の総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`v_{ij}` の変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   Jastrow パラメータ :math:`v_{ij}` は実数に限られるため ``0`` を指定します。
   ペア軌道が複素数の場合も、この因子に 0 以外を指定すると入力エラーになります。

-  [ int03 ], [ int04 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`v_{ij}` の変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int06 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`v_{ij}` の変分パラメータの種類を表します(最適化有無の設定用)。0以上[int01]未満で指定します。

-  [ int07 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int06]で指定した :math:`v_{ij}` の変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int07 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

Spin Jastrow指定ファイル(spinjastrow.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Spin Jastrow因子

.. math::

   {\cal P}_{SJ}=\exp\left[\sum_{i<j} v^s_{ij} m_i m_j\right],
   \quad m_i=n_{i\uparrow}-n_{i\downarrow}

の設定を行います。指定するパラメータはサイト番号 :math:`i, j` と
:math:`v^s_{ij}` の変分パラメータの番号です。以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、 :math:`N_{sj}` は変分パラメータの種類の数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_s\times (N_s-1)`) 行: [int03] [int04] [int05]

-  (6+ :math:`N_s\times (N_s-1)` ) -
   (5+ :math:`N_s\times (N_s-1)` + :math:`N_{sj}`)行：[int06] [int07]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`v^s_{ij}` の変分パラメータの種類の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** :math:`v^s_{ij}` の変分パラメータの種類の総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`v^s_{ij}` の変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   SpinJastrow パラメータ :math:`v^s_{ij}` は実数に限られるため ``0`` を指定します。
   ペア軌道が複素数の場合も、この因子に 0 以外を指定すると入力エラーになります。

-  [ int03 ], [ int04 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`v^s_{ij}` の変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int06 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`v^s_{ij}` の変分パラメータの種類を表します(最適化有無の設定用)。0以上[int01]未満で指定します。

-  [ int07 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int06]で指定した :math:`v^s_{ij}` の変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int07 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

-  [ int03 ] と [ int04 ] が同じサイトを指す場合はエラー終了します。

-  各サイトペアについて :math:`(i,j)` と :math:`(j,i)` の両方を指定する必要があります。また、両者の変分パラメータ番号は同一でなければなりません。

BackFlow 指定ファイル (rangebf.def, bf.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

BackFlow 相関は、電子配置に依存してペア軌道
:math:`f_{ij}` を有効なペア軌道 :math:`f^b_{ij}` に置き換える相関因子です。
エキスパートモードでは ``namelist.def`` に ``BFRange`` と ``BF`` の
2 つのキーワードを両方指定して有効化します。片方だけを指定した場合は
エラー終了します。

::

    BFRange  rangebf.def
    BF       bf.def

``BFRange`` は各中心サイトから BackFlow が参照する近傍サイトと距離シェルを
指定し、``BF`` はそれらの近傍ペアに対する BackFlow group と最適化フラグを
指定します。現時点の実装はエキスパートモード入力のみを対象としており、
StdFace/Standard mode はこれらのファイルを生成しません。

波動関数の形
^^^^^^^^^^^^

BackFlow 付きペア積波動関数の定義は、Ido ら [Ido2015_] の格子 BackFlow
拡張に従っています。Slater 行列式に対する格子 BackFlow については
Tocchio ら [Tocchio2008_], [Tocchio2011_] も参照してください。
現行実装では BackFlow とスピン射影は併用できないため、BackFlow を使う場合の
波動関数は、BackFlow と併用可能な対角相関因子をまとめて
:math:`{\cal P}_{\rm corr}` と書くと、概念的には

.. math::

   |\Psi^b\rangle
     = {\cal P}_{\rm corr} {\cal L}_{K} |\phi^b\rangle

です。:math:`{\cal L}_{K}` は運動量射影です。運動量射影を用いない場合は
恒等演算子とみなします。実空間配置 :math:`x` で展開すると、

.. math::

   {\cal L}_{K}|\phi^b\rangle
     = \sum_x \left(\frac{N}{2}\right)!
       \sum_{\boldsymbol R} e^{i{\boldsymbol K}\cdot{\boldsymbol R}}
       {\rm Pf}\left[X^b(x_{-{\boldsymbol R}})\right] |x\rangle .

ここで :math:`N` は電子数、:math:`{\boldsymbol R}` は並進ベクトル、
:math:`{\rm Pf}` は Pfaffian です。配置 :math:`x_{\boldsymbol R}` 中の
:math:`n` 番目・ :math:`m` 番目の電子サイトを :math:`i_n, i_m` とすると、
歪対称行列 :math:`X^b` の成分は

.. math::

   X^b_{nm}(x_{\boldsymbol R})
     =
     f^b_{T_{\boldsymbol R}(i_n),T_{\boldsymbol R}(i_m)}
       (x_{\boldsymbol R})
     -
     f^b_{T_{\boldsymbol R}(i_m),T_{\boldsymbol R}(i_n)}
       (x_{\boldsymbol R})

で与えられます。BackFlow は、元のペア軌道 :math:`f_{ij}` を次の
配置依存ペア軌道 :math:`f^b_{ij}(x)` に置き換えます。

.. math::

   f^b_{i_n i_m}(x)
     =
     \sum_{\mu,\nu=0}^{3}\sum_{\tau,\tau'}
     \eta^{\mu\nu}_{\tau\tau'}
     \Theta^{\mu\uparrow}_{i_n,i_n+\tau}(x)
     \Theta^{\nu\downarrow}_{i_m,i_m+\tau'}(x)
     \phi(i_n,i_n+\tau)\phi(i_m,i_m+\tau')
     f_{i_n+\tau,i_m+\tau'} .

:math:`\tau,\tau'` は ``BFRange`` で列挙した近傍サイトを表し、
:math:`\eta^{\mu\nu}_{\tau\tau'}` が BackFlow 変分パラメータです。
mVMC の ``ProjBF`` はこの :math:`\eta` を平坦化して格納したものです。
``BF`` ファイルは、各 :math:`(i,j,\tau,\tau')` に対する BackFlow group と
最適化フラグを指定します。現在の実装では group は 0 のみ指定できます。

:math:`\Theta` は配置 :math:`x` 上の局所的な doublon/holon パターンを
表す対角量です。:math:`h_{i\sigma}=1-n_{i\sigma}`,
:math:`D_i=n_{i\uparrow}n_{i\downarrow}`,
:math:`H_i=(1-n_{i\uparrow})(1-n_{i\downarrow})` とすると、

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

BackFlow 無しの極限は
:math:`\eta^{00}_{0,0}=1` かつその他の :math:`\eta=0` です。
mVMC の入力ではこれが ``ProjBF[0]=1``、``ProjBF[k>0]=0`` に対応します。

結合の位相 :math:`\phi(i,k)=\pm1` は hopping と同じゲージで
``BFRange`` に指定します。有向の中心→近傍チャネルのそれぞれに掛け、
ペアの正逆両方向に適用します。base 項は :math:`\phi(i,i)=1` で、
占有数の count と base 項の活性化条件には位相を混ぜません。

符号付き変換 :math:`U` の評価では、変換後の結合
:math:`\phi(Ui,Uk)\phi(Uj,Ul)` と、従来の **中心サイト** の符号
:math:`s_U(i)s_U(j)` を使用します。reader は使用する各変換に対して
:math:`\phi(Ui,Uk)=s_U(i)s_U(k)\phi(i,k)` を検査します。
この関係に含まれる近傍サイトの符号を軌道符号としてもう一度掛けてはいけません。
FSZ では ``TransSym`` と ``OptTrans`` の合成写像・合成符号を用います。

物理的な契約は三つに分かれます。局所 Z2 ゲージ変換
:math:`f_{ij}\mapsto g_i g_j f_{ij}`、
:math:`\phi(i,k)\mapsto g_i g_k\phi(i,k)` に対して BackFlow 軌道も共変です。
射影前の ansatz の並進共変性には、元軌道が指定した並進部分群に対して共変である
という追加の前提が必要です。射影演算では、一般の元軌道に対しても変換後の配置と
結合を評価し、そのような元軌道の対称性は仮定しません。

パラメータ数
^^^^^^^^^^^^

``rangebf.def`` の ``Nrange`` と ``NzBF``、``bf.def`` の
``NBackFlowIdx`` から、BackFlow の変分パラメータ数は以下のように決まります。

.. math::

   \begin{aligned}
   N_{\rm rangeIdx}
     &= 3\frac{N_{\rm range}-1}{N_z^{\rm BF}} + 1,\\
   N_{\rm BFIdxTotal}
     &= \frac{N_{\rm rangeIdx}(N_{\rm rangeIdx}+1)}{2},\\
   N_{\rm ProjBF}
     &= N_{\rm BFIdxTotal} N_{\rm BackFlowIdx}.
   \end{aligned}

``Nrange`` は各中心サイトに対して列挙するサイト数で、自サイトを含みます。
``NzBF`` は 1 つの非ゼロ距離シェルに含まれるサイト数です。
``Nrange-1`` は ``NzBF`` で割り切れる必要があります。
BackFlow が無い極限は ``ProjBF[0]=1``、``ProjBF[k>0]=0`` です。
すべての ``ProjBF`` を 0 にすることは BackFlow 無しの極限ではありません。
初期値ファイルを使わない場合、mVMC はこの identity 初期値を設定します。

BFRange ファイル (rangebf.def)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

以下に 1 次元 4 サイト周期鎖で、自サイトと左右最近接を BackFlow 範囲にする例を示します。
この例では ``Nrange=3``、``NzBF=2`` です。
``rangebf.def`` は 10 行のヘッダを持ち、本文は 11 行目から始まります。
1-5 行目は mVMC の ``*.def`` ファイル共通ヘッダ、6-10 行目は
BackFlow 用の追加ヘッダです。7 行目の ``Nrange`` 行は読み飛ばされますが、
可読性と既存入力との整合のため、2 行目と同じ内容を書きます。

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

ファイル形式
^^^^^^^^^^^^

-  1-5行: 共通ヘッダ。2行目は ``Nrange`` [int01] [int02] とします。

-  6-10行: BackFlow 用の追加ヘッダ。読み込み時には読み飛ばされますが省略できません。
   7 行目にも ``Nrange`` [int01] [int02] を書くことを推奨します。

-  11 - (10 + :math:`N_s \times` [int01]) 行:
   [int03] [int04] [int05] [int06]

パラメータ
^^^^^^^^^^

-  [ int01 ]

   **形式 :** int型 (1以上)

   **説明 :** 各中心サイトから列挙する BackFlow 範囲のサイト数。
   自サイトを必ず含めます。

-  [ int02 ]

   **形式 :** int型 (1以上)

   **説明 :** 1 つの非ゼロ距離シェルに含まれるサイト数。
   [int01] - 1 は [int02] で割り切れる必要があります。

-  [ int03 ]

   **形式 :** int型

   **説明 :** 中心サイト番号。0以上 ``Nsite`` 未満で指定します。

-  [ int04 ]

   **形式 :** int型

   **説明 :** [int03] から見た BackFlow 範囲内のサイト番号。
   0以上 ``Nsite`` 未満で指定します。

-  [ int05 ]

   **形式 :** int型

   **説明 :** 距離シェル番号。自サイトは必ず 0 とし、非ゼロ距離シェルは
   1 以上 :math:`(N_{\rm range}-1)/N_z^{\rm BF}` 以下で指定します。

使用ルール
^^^^^^^^^^

-  各中心サイト [int03] について、ちょうど ``Nrange`` 行を指定する必要があります。

-  各中心サイトには自サイト行 ``i i 0`` が必須です。
   ``i==j`` でシェル番号が 0 以外、または ``i!=j`` でシェル番号が 0 の行は
   エラーになります。

-  同じ中心サイトと範囲サイトの組 ``(i,j)`` を重複して指定することはできません。

-  範囲の関係は相互でなければなりません。自サイト以外の行 ``i j ...`` で
   中心サイト ``i`` の範囲にサイト ``j`` を含めた場合、逆向きの行 ``j i ...`` も
   必要です (両行のシェル番号は一致していなくても構いません)。
   BackFlow の増分更新は、Theta の個数が変化し得る anchor サイトを集めるときに
   この相互性を仮定しているため、非対称な ``BFRange`` は入力時に
   ``BFRange must be mutual`` というエラーで拒否されます。

第 4 列 [int06] は結合の境界位相 :math:`\phi(i,j)` （整数 +1 または -1）です。
AP 入力（``NMPTrans`` が負）では全行に必須です。PBC は全行 3 列（位相を +1 と解釈）、
または全行 4 列・位相全 +1 を受理します。上の例は互換 PBC 形式です。
4 サイト AP 鎖では ``0 3 1`` と ``3 0 1`` の行に -1、その他の行に +1 を追加します。

本文は 1 物理行に空白区切りの整数を 3 個または 4 個記載し、全行の列数を統一します。
空行・コメント・余分な列や行・数値への接尾辞・整数 overflow は拒否します。
最終行の改行は省略可能です。自サイトの位相は +1、逆向き結合の位相は同じ値とします。

位相は pair 軌道と同じゲージの境界接続を表し、hopping 振幅の符号ではありません。
境目の横断が一意に定まる結合を使います。AP 方向の変位が L/2 の antipodal 結合は
対象外です。``abs(NMPTrans)`` で実際に使用する全並進は range・shell と
:math:`\phi(Ui,Uk)=s_U(i)s_U(k)\phi(i,k)` を保存する必要があります。
orbital-general では使用する OptTrans との合成および両者の符号を含めて検査します。
未使用の並進行は BackFlow に追加の対称性を課しません。恒等変換のみでは非自明な
境界の周回位相を検査できないため、物理的に正しい境目は入力生成側で保証してください。
使用変換と不整合な入力は sampling 前に拒否します。

旧来の位相なし AP 入力とその最適化 parameter は別の波動関数を表します。
互換スイッチはありません。旧結果の再現には旧 binary、source/submodule revision、
入力・parameter の hash を保持し、新定義では再最適化してください。

BF ファイル (bf.def)
^^^^^^^^^^^^^^^^^^^^

``BF`` ファイルでは、``BFRange`` で定義した近傍の組に BackFlow group を
割り当てます。現在の実装では ``NBackFlowIdx==1`` のみをサポートするため、
group 番号 [int06] は常に 0 です。
``bf.def`` も 10 行のヘッダを持ち、本文は 11 行目から始まります。
1-5 行目は mVMC の ``*.def`` ファイル共通ヘッダ、6-10 行目は
BackFlow 用の追加ヘッダです。7 行目の ``NBackFlowIdx`` 行は読み飛ばされますが、
可読性と既存入力との整合のため、2 行目と同じ内容を書きます。

例:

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

compact 形式:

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

``NBackFlowIdx==1`` の場合は compact 形式を使い、
:math:`N_s^2 N_{\rm range}^2` 行の BackFlow group 行を省略できます。
この形式では、全ての近傍ペアの BackFlow group 番号は暗黙に 0 として扱われます。
上に示した従来の full 形式も引き続き使用できます。

ファイル形式
^^^^^^^^^^^^

-  1-5行: 共通ヘッダ。2行目は ``NBackFlowIdx`` [int01] とします。

-  6-10行: BackFlow 用の追加ヘッダ。読み込み時には読み飛ばされますが省略できません。
   7 行目にも ``NBackFlowIdx`` [int01] を書くことを推奨します。

-  従来の full 形式では、11 - (10 + :math:`N_s^2 N_{\rm range}^2`) 行:
   [int02] [int03] [int04] [int05] [int06]

-  compact 形式では、11 行目に ``BFCompact 1`` を書きます。

-  どちらの形式でも、続く :math:`N_{\rm ProjBF}` 行:
   [int07] [int08]

パラメータ
^^^^^^^^^^

-  [ int01 ]

   **形式 :** int型

   **説明 :** BackFlow group 数。現在の実装では 1 のみ指定できます。

-  [ int02 ], [ int03 ]

   **形式 :** int型

   **説明 :** BackFlow で補正する元のサイト対 :math:`(i,j)`。
   どちらも 0 以上 ``Nsite`` 未満で指定します。

-  [ int04 ], [ int05 ]

   **形式 :** int型

   **説明 :** ``BFRange`` で指定した近傍サイト。
   [int04] は [int02] の BackFlow 範囲に、[int05] は [int03] の
   BackFlow 範囲に含まれている必要があります。

-  [ int06 ]

   **形式 :** int型

   **説明 :** BackFlow group 番号。現在の実装では 0 のみ指定できます。

-  [ int07 ]

   **形式 :** int型

   **説明 :** BackFlow 変分パラメータ ``ProjBF`` の番号。
   0 以上 ``NProjBF`` 未満を重複なくすべて指定します。

-  [ int08 ]

   **形式 :** int型

   **説明 :** [int07] で指定した ``ProjBF`` を最適化する場合は 1、
   固定する場合は 0 とします。``ProjBF[0]`` の虚部は常に固定されます。

使用ルール
^^^^^^^^^^

-  ``BFRange`` と ``BF`` は必ず両方を ``namelist.def`` に指定してください。

-  従来の full 形式では、``BF`` のサイト行は、全ての :math:`i,j` と
   :math:`x_0 \in {\rm BFRange}(i)`、:math:`x_1 \in {\rm BFRange}(j)`
   の組を 1 回ずつ指定する必要があります。行数は
   :math:`N_s^2 N_{\rm range}^2` です。

-  compact 形式では、11 行目に ``BFCompact 1`` を書き、サイト行を省略します。
   この形式は ``NBackFlowIdx==1`` の場合のみ使用できます。省略された
   BackFlow group 番号は 0 として扱われます。

-  ``ProjBF[0]`` は BackFlow の base 項にも使われるため、identity 初期点では
   ``ProjBF[0]=1`` とします。初期値ファイルや再開ファイルを使う場合、
   ``ProjBF[0]`` の虚部は 0 にしてください。

制限事項
^^^^^^^^

BackFlow は現時点では以下の範囲でのみ使用できます。範囲外の入力は
エラー終了します。

-  ``NBackFlowIdx==1`` のみ。複数 BackFlow group は未対応です。

-  ローカル更新は、通常の ``Orbital`` / ``OrbitalAntiParallel`` （非 FSZ）では
   ``NExUpdatePath==0`` （hopping）または ``NExUpdatePath==1`` （hopping + exchange）、
   ``OrbitalGeneral`` （FSZ）では ``NExUpdatePath==0`` のみ。
   t-J 用更新経路、Kondo update、doublon-only update、``NExUpdatePath>=2`` の
   pure-spin / weighted local update との併用は未対応です。

-  ペア軌道は ``Orbital`` / ``OrbitalAntiParallel`` の通常形式、または
   ``OrbitalGeneral`` / FSZ を使用できます。``OrbitalGeneral`` では固定
   :math:`S_z` sector と ``2Sz=-1`` の両方を使用できます。``2Sz=-1`` では
   conduction electron の hopping / spin flip sampler と、spin-changing
   ``Transfer`` / ``OneBodyG`` / ``TwoBodyG`` が有効になります。
   局在スピンと BackFlow の併用は未対応です。

-  スピン射影は未対応です。``NSPGaussLeg==1`` を指定してください。

-  RBM、Twist、``NQPOptTrans>1`` は未対応です。周期境界に加えて、負の
   ``NMPTrans`` で指定する反周期境界（``APFlag=1``）を使用できます。
   非FSZのBackFlow（BackFlow :math:`N` 体入力を含む）では ``reweight=1`` を
   受理し、BackFlowなしの測定と同じreweighting factorを使います。
   BF-FSZでは引き続きエラー終了します。
   Single Lanczos Step は ``NVMCCalMode=1`` かつ ``NLanczosMode=1``
   のみ使用でき、Hamiltonian は ``Transfer`` と number-operator 型の
   対角相互作用に限定されます。``OrbitalGeneral`` / FSZ の
   spin-changing ``Transfer`` は ``2Sz=-1`` の場合だけ使用できます。
   ``NLanczosMode>=2``、2nd Lanczos、および ``NBodyG`` /
   ``NBodyInterAll`` に対する BackFlow の Lanczos 補正は未対応です。

-  ``abs(NMPTrans)>1`` による運動量射影は ``OrbitalGeneral`` / FSZ と
   通常の ``Orbital`` / ``OrbitalAntiParallel`` の両形式で、周期・反周期の
   どちらでも使用できます。``abs(NMPTrans)`` は TransSym の ``NQPTrans``
   以下でなければなりません。通常の non-FSZ 形式では ``OptTrans`` を
   rejectし、FSZでは ``NQPOptTrans==1`` の範囲で従来の ``OptTrans`` supportを
   維持します。non-FSZ の ``abs(NMPTrans)>1`` では sampling、Green関数、
   Hamiltonian、1st Lanczos、N体評価を correctness-first の完全
   Slater/Pfaffian再構築で処理します。単一patternでも変換が非恒等、または
   変換符号に負値がある場合は同じ再構築を使用します。恒等変換・符号全 +1 の
   単一patternでは、周期・反周期の両方で Slater の行更新を使用します。
   non-FSZ の行更新経路の Pfaffian 評価と、両経路の accept 時の Pfaffian・逆行列
   評価には、以下の block 分解を使います。占有行列 :math:`A` の同スピン block が
   厳密に 0 であることを検査し、
   反対スピンの :math:`N_e\times N_e` block :math:`F` から
   :math:`\operatorname{Pf}(A)=(-1)^{N_e(N_e-1)/2}\det(F)` として評価します。
   accept 時の逆行列は同じ :math:`F` の LU 分解から再構築して、増分式の桁落ちを
   避けます。全面再構築経路の proposal・Green 関数の評価、および両経路の sampler
   回復評価には、従来の :math:`2N_e\times 2N_e` Pfaffian の直接分解を使います。
   legacy counter は Slater 行更新の
   実行回数であり、Pfaffian/逆行列の増分計算や速度向上を保証するものではありません。
   手動退避用の ``MVMC_BF_FORCE_CANONICAL_NONFSZ=1`` は Slater 全再構築を
   選択します。この変数は 0/1 のみを受理し、MPI rank 0 で解析して配布します。
   起動時に経路と理由を表示します。数値失敗時は同じ候補・同じ乱数で検査付きの
   再評価を行い、回復不能なら計算全体を停止します。数値失敗を通常の Metropolis
   reject として処理しません。この回復処理は sampler の proposal / commit に
   限定されます。Hamiltonian と Green 関数の評価中に数値失敗した場合は、sampler
   状態を変更せず、その場で計算全体を停止します。

-  ``Orbital`` / ``OrbitalAntiParallel`` の通常形式では、Hamiltonian は
   ``Trans``、number-operator 型の相互作用（``CoulombIntra``,
   ``CoulombInter``, ``Hund``）、および二体項 ``PairHop``、``Exchange``、
   ``InterAll`` （スピンを保存する因子対）を使用できます。二体項は
   BackFlow 用の二体 Green 関数で評価され、局所エネルギーのループは
   項について OpenMP 並列化されています。

-  ``OrbitalGeneral`` / FSZ でも、``PairHop``、``Exchange``、``InterAll`` を
   使用できます。測定用の ``OneBodyG``、``TwoBodyG``、``TwoBodyGEx`` は
   general spin label に対応します。``NBodyG`` と ``NBodyInterAll`` で
   general spin labelを使えるのは ``2Sz=-1`` の場合だけで、固定
   :math:`S_z` sectorでは全ての :math:`N` 体因子がスピンを保存する必要があります。
   BackFlow :math:`N` 体入力では複素変分パラメータと
   ``NLanczosMode=0`` が必要です。``NLanczosMode=1`` との併用時は
   ``PairHop``、``Exchange``、``InterAll``、``NBodyG``、
   ``NBodyInterAll`` が対象外です。

-  Standard mode / StdFace から BackFlow 入力は生成されません。
   BackFlow を使う場合は、エキスパートモード入力として ``BFRange`` と ``BF`` を
   手動で用意してください。

BackFlow :math:`N` 体機能のsupport matrix
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :widths: 28 17 20 35
   :header-rows: 1

   * - BackFlow modeまたは設定
     - ``NBodyG``
     - ``NBodyInterAll``
     - 条件
   * - ``Orbital`` / ``OrbitalAntiParallel``
     - 対応
     - 対応
     - 複素変分パラメータ、spin-conserving因子、
       ``NLanczosMode=0``。
   * - ``OrbitalGeneral`` / FSZ、固定 :math:`S_z`
     - 対応
     - 対応
     - 複素変分パラメータ、spin-conserving因子、
       ``NLanczosMode=0``。
   * - ``OrbitalGeneral`` / FSZ、``2Sz=-1``
     - 対応
     - 対応
     - 複素変分パラメータ、spin-changing因子を使用可能、
       ``NLanczosMode=0``。
   * - 実変分パラメータ
     - エラー終了
     - エラー終了
     - real BackFlow :math:`N` 体measurement/local-energy kernelは未実装。
   * - ``reweight=1``
     - 受理（非FSZ）
     - 受理（非FSZ）
     - 非FSZのBackFlowは測定のreweighting factorを全ての蓄積量に掛けます
       （BackFlowなしの測定と同じ）。FSZ BackFlowでは引き続きエラー終了。
   * - ``NLanczosMode>0``
     - エラー終了
     - エラー終了
     - :math:`N` 体Lanczos補正は未実装。

DH2指定ファイル
~~~~~~~~~~~~~~~

.. math::

   {\cal P}_{d-h}^{(2)}= \exp \left[ \sum_t \sum_{n=0}^2
   (\alpha_{2nt}^d \sum_{i}\xi_{i2nt}^d+\alpha_{2nt}^h \sum_{i}\xi_{i2nt}^h)\right]

で表される2サイトのdoublon-holon相関因子の設定を行います。
指定するパラメータはサイト番号 :math:`i` とその周囲2サイト、
:math:`\alpha_{2nt}^{d,h}` の変分パラメータの番号で、
変分パラメータは各サイト毎に :math:`t` 種類設定します。
各パラメータ、演算子に関する詳細は文献 [Tahara2008_ ]をご覧ください。
以下にファイル例を記載します。

::

    ====================================
    NDoublonHolon2siteIdx 2
    ComplexType 0
    ====================================
    ====================================
       0     5   15    0
       0    13    7    1
       1     6   12    0
       1    14    4    1
     (continue...)
      15     0   10    0
      15     8    2    1
       0     1
       1     1
       2     1
    (continue...)
      10     1
      11     1

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、 :math:`N_{\rm dh2}` は変分パラメータの種類の数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_s\times N_{\rm dh2}`)行:
   [int03] [int04] [int05] [int06]

-  (6+ :math:`N_s\times N_{\rm dh2}`) -
   (5+ :math:`(N_s+6) \times N_{\rm dh2}`)行：[int07] [int08]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   変分パラメータのセット総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 変分パラメータのセット総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明
   :** 変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの型を指定します。0が実数、1が複素数に対応します。

-  [ int03 ], [ int04 ],
   [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int06 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int07 ]

   **形式 :** int型 (空白不可)

   **説明 :** 変分パラメータの種類を表します(最適化有無の設定用)。値は

   -  | :math:`n`: 周囲のdoublon(holon)数 (0, 1, 2)

   -  | :math:`s`: 中心がdoublonの場合 :math:`0`,
        中心がholonの場合 :math:`1`

   -  :math:`t`: 変分パラメータのセット番号(0, :math:`\cdots` [int1]-1)

   として、 :math:`(2n+s)\times` [int01] :math:`+t` を設定します。

-  [ int08 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int07]で指定した変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int08 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

DH4指定ファイル
~~~~~~~~~~~~~~~

.. math::

   {\cal P}_{d-h}^{(4)}= \exp \left[ \sum_t \sum_{n=0}^4
   (\alpha_{4nt}^d \sum_{i}\xi_{i4nt}^d+\alpha_{4nt}^h \sum_{i}\xi_{i4nt}^h)\right]

で表される4サイトのdoublon-holon相関因子の設定を行います。
指定するパラメータはサイト番号 :math:`i` とその周囲4サイト、
:math:`\alpha_{4nt}^{d,h}` の変分パラメータの番号で、
変分パラメータは各サイト毎に :math:`t` 種類設定します。
各パラメータ、演算子に関する詳細は文献[Tahara2008_ ]をご覧ください。
以下にファイル例を記載します。

::

    ====================================
    NDoublonHolon4siteIdx 1
    ComplexType 0
    ====================================
    ====================================
       0     1    3    4   12    0
       1     2    0    5   13    0
       2     3    1    6   14    0
       3     0    2    7   15    0
     (continue...)
      14    15   13    2   10    0
      15    12   14    3   11    0
       0     1
       1     1
    (continue...)
       8     1
       9     1

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、 :math:`N_{\rm dh4}` は変分パラメータの種類の数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_s\times N_{\rm dh4}`)行:
   [int03] [int04] [int05] [int06] [int07] [int08]

-  (6+ :math:`N_s\times N_{\rm dh4}`) -
   (5+ :math:`(N_s+10) \times N_{\rm dh4}`)行：[int09] [int10]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   変分パラメータのセット総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 変分パラメータのセット総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの型を指定します。0が実数、1が複素数に対応します。

-  [ int03 ], [ int04 ],
   [ int05 ], [ int06 ],
   [ int07 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int08 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int09 ]

   **形式 :** int型 (空白不可)

   **説明 :** 変分パラメータの種類を表します(最適化有無の設定用)。値は

   -  | :math:`n`: 周囲のdoublon(holon)数 (0, 1, 2, 3, 4)

   -  | :math:`s`: 中心がdoublonの場合 :math:`0`,
        中心がholonの場合 :math:`1`

   -  :math:`t`: 変分パラメータのセット番号(0, :math:`\cdots` [int1]-1)

   として、 :math:`(2n+s)\times` [int01] :math:`[2]+t` を設定します。

-  [ int10 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int09]で指定した変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int10 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

GeneralRBM_PhysLayer指定ファイル
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

RBM因子

.. math::

   {\cal N}_{\rm General RBM}= \exp \left[ \sum_i a_{i\sigma} n_{i\sigma} \right] \prod_k^{N_{\rm neuronGeneral}} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right]

のうち、 :math:`\exp \left[ \sum_i a_{i\sigma} n_{i\sigma} \right]` の設定を行います。指定するパラメータはサイト番号 :math:`i`、スピン番号 :math:`\sigma`、および :math:`a_{i \sigma}` の変分パラメータの番号です。以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、 :math:`N_v` は変分パラメータの種類の数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`2N_s`) 行: [int03] [int04] [int05]

-  (6+ :math:`2N_s` ) -
   (5+ :math:`2N_s` + :math:`N_v`)行：[int06] [int07]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`a_{i \sigma }` の変分パラメータの種類の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** :math:`a_{i \sigma }` の変分パラメータの種類の総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`a_{i \sigma }` の変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`a_{i \sigma }` の変分パラメータの型を指定します。0が実数、1が複素数に対応します。

-  [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int04 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   スピン番号を指定する整数。0もしくは1で指定します。

-  [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`a_{i \sigma }` の変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int06 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`a_{i \sigma }` の変分パラメータの種類を表します(最適化有無の設定用)。0以上[int01]未満で指定します。

-  [ int07 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int06]で指定した :math:`a_{i \sigma }` の変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  本機能はベータ版のため、使用には十分注意してください。また、正式リリースした際に、ファイル形式や実装が変更される可能性があります。

-  ``ComplexType=0`` と ``ComplexType=1`` の両方を指定できます。RBM層を含む有効な変分パラメータ定義がすべて ``ComplexType=0`` の場合、mVMCは実数VMC経路を使用します。いずれか1つでも ``ComplexType=1`` の定義があれば複素数経路を使用します。実数RBMは ``Orbital`` （``OrbitalGeneral`` / FSZは不可）、``NExUpdatePath=0`` または ``1``、``NLanczosMode=0`` の組合せに対応します。BackFlowおよびPower Lanczosとの併用には対応していません。同じ経路選択と制約がChargeRBMおよびSpinRBMの各層定義にも適用されます。FSZのサンプリング・測定ではRBM因子が未実装のため、FSZとRBMを併用する入力は実数・複素数ともにエラーになります。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int07 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。


GeneralRBM_HiddenLayer指定ファイル
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

RBM因子

.. math::

   {\cal N}_{\rm General RBM}= \exp \left[ \sum_i a_{i\sigma} n_{i\sigma} \right] \prod_k^{N_{\rm neuronGeneral}} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right]


のうち、 :math:`\prod_k^{N_{\rm neuronGeneral}} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right]` の隠れ層のみが関わる箇所の設定を行います。指定するパラメータは隠れニューロンの番号 :math:`k` と :math:`h_{k}` の変分パラメータの番号です。以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_{\rm neuronGeneral}` は隠れニューロンの数、 :math:`N_v` は変分パラメータの種類の数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_{\rm neuronGeneral}`) 行: [int03] [int04]

-  (6+ :math:`N_{\rm neuronGeneral}` ) -
   (5+ :math:`N_{\rm neuronGeneral}` + :math:`N_v`)行：[int05] [int06]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`h_{k}` の変分パラメータの種類の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** :math:`h_{k}` の変分パラメータの種類の総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`h_{k}` の変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`h_{k}` の変分パラメータの型を指定します。0が実数、1が複素数に対応します。

-  [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``NneuronGeneral`` 未満で指定します。

-  [ int04 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`h_{k}` の変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`h_{k}` の変分パラメータの種類を表します(最適化有無の設定用)。0以上[int01]未満で指定します。

-  [ int06 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int06]で指定した :math:`h_{k}` の変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  本機能はベータ版のため、使用には十分注意してください。また、正式リリースした際に、ファイル形式や実装が変更される可能性があります。

-  ``ComplexType=0`` と ``ComplexType=1`` の両方を指定できます。実数RBMの対応範囲と制約は上記のGeneralRBM_PhysLayer指定ファイルの節を参照してください。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int06 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

GeneralRBM_PhysHidden指定ファイル
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

RBM因子

.. math::

   {\cal N}_{\rm General RBM}= \exp \left[ \sum_i a_{i\sigma} n_{i\sigma} \right] \prod_k^{N_{\rm neuronGeneral}} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right]


のうち、 :math:`\prod_k^{N_{\rm neuronGeneral}} \cosh \left[ b_k + \sum_{i\sigma} W_{i\sigma k} n_{i\sigma} \right]` の隠れ層と物理層どちらも関わる箇所の設定を行います。 指定するパラメータはサイト番号、スピン番号、および隠れニューロンの番号 :math:`i \sigma k` と :math:`W_{i \sigma k}` の変分パラメータの番号です。以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、:math:`N_{\rm neuronGeneral}` は隠れニューロンの数、 :math:`N_v` は変分パラメータの種類の数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`2 N_s N_{\rm neuronGeneral}`) 行: [int03] [int04] [int05] [int06]

-  (6+ :math:`2 N_s N_{\rm neuronGeneral}` ) -
   (5+ :math:`2 N_s N_{\rm neuronGeneral}` + :math:`N_v`)行：[int07] [int08]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`W_{i \sigma k}` の変分パラメータの種類の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** :math:`W_{i \sigma k}` の変分パラメータの種類の総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   :math:`W_{i \sigma k}` の変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`W_{i \sigma k}` の変分パラメータの型を指定します。0が実数、1が複素数に対応します。

-  [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int04 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   スピン番号を指定する整数。0もしくは1で指定します。

-  [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``NneuronGeneral`` 未満で指定します。

-  [ int06 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`W_{i \sigma k}` の変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int07 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   :math:`W_{i \sigma k}` の変分パラメータの種類を表します(最適化有無の設定用)。0以上[int01]未満で指定します。

-  [ int08 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int06]で指定した :math:`W_{i \sigma k}` の変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  本機能はベータ版のため、使用には十分注意してください。また、正式リリースした際に、ファイル形式や実装が変更される可能性があります。

-  ``ComplexType=0`` と ``ComplexType=1`` の両方を指定できます。実数RBMの対応範囲と制約は上記のGeneralRBM_PhysLayer指定ファイルの節を参照してください。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int08 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

Orbital/OrbitalAntiParallel指定ファイル(orbitalidx.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math:: |\phi_{\rm pair} \rangle = \left[\sum_{i, j=1}^{N_s} f_{ij}c_{i\uparrow}^{\dagger}c_{j\downarrow}^{\dagger} \right]^{N/2}|0 \rangle

で表されるペア軌道の設定を行います。指定するパラメータはサイト番号 :math:`i, j` と変分パラメータの種類を設定します。以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、 :math:`N_{\rm o}` は変分パラメータの種類の数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_s^2`)行: [int03] [int04] [int05] [int06]

-  (6+ :math:`N_s^2`) - (5+ :math:`N_s^2+N_{\rm o}`)行：[int07] [int08]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   変分パラメータのセット総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 変分パラメータのセット総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの型を指定します。0が実数、1が複素数に対応します。

-  [ int03 ], [ int04 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int06 ]

   **形式 :** int型

   **説明 :**
   反周期境界条件モードがON( ``ModPara`` ファイルで ``NMPTrans`` が負の場合に有効)の場合、変分パラメータ :math:`f_{ij}` の番号の他に符号を反転するか否かを直接指定する。 [ int06 ] = :math:`\pm1` により符号を指定する。反周期境界条件モードがOFFの場合は省略可能。

-  [ int07 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの種類を表します(最適化有無の設定用)。0以上[int01]未満で指定します。

-  [ int08 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int07]で指定した変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int08 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

-  canonical計算の読込みではOptFlag行のindex列を読みますが、flagは行順に
   代入します。OptFlag行はindex順（``0``, ``1``, ...）に記載してください。

-  反平行のgrand-canonical mode（``NGrandCanonical=1`` で本ファイルだけを
   軌道入力とする場合）では厳格に読み込み、各行は検査を終えてから格納します。

   * 2行目はパラメータ数が正、3行目の ``ComplexType`` は0か1で、
     :math:`(2N_s)^2` がsigned intに収まる必要があります。
   * pair blockはちょうど :math:`N_s^2` 行で、全 :math:`(i,j)` が1回ずつ現れ、
     パラメータindexが範囲内である必要があります。``NMPTrans>0`` では3列か
     4列の整数で4列目は無視し、``NMPTrans<0`` では4列が必須で4列目は
     :math:`\pm1` です。整数でない値、int範囲外の値、余剰列はどちらでも
     エラーです。
   * OptFlag blockはちょうど [ int01 ] 行の ``index flag`` で、全indexが1回ずつ
     現れ、flagは0か1です。このmodeでは行の順序は任意で、これは
     grand-canonical用readerの拡張です。index順の記載を推奨します。
   * その後に置けるのは空行だけです。block内の空行、コメント、余剰行は
     エラーです。

OrbitalParallel指定ファイル
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math:: |\phi_{\rm pair} \rangle = \left[\sum_{i, j=1}^{N_s} f_{i\sigma j\sigma}c_{i\sigma}^{\dagger}c_{j\sigma}^{\dagger} \right]^{N/2}|0 \rangle

で表されるペア軌道の設定を行います。指定するパラメータはサイト番号 :math:`i, j` と変分パラメータの種類を設定します。以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、 :math:`N_{\rm o}` は変分パラメータの種類の数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_s*(N_s-1)/2`)行: [int03] [int04] [int05] [int06]

-  (6+ :math:`N_s*(N_s-1)/2`) -
   (5+ :math:`N_s*(N_s-1)/2+N_{\rm o}`)行：[int07] [int08]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   変分パラメータのセット総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 変分パラメータのセット総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの型を指定します。0が実数、1が複素数に対応します。

-  [ int03 ], [ int04 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int06 ]

   **形式 :** int型

   **説明 :**
   反周期境界条件モードがON( ``ModPara`` ファイルで ``NMPTrans`` が負の場合に有効)の場合、変分パラメータ :math:`f_{ij}` の番号の他に符号を反転するか否かを直接指定する。 [ int06 ] = :math:`\pm1` により符号を指定する。反周期境界条件モードがOFFの場合は省略可能。

-  [ int07 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの種類を表します(最適化有無の設定用)。0以上[int01]未満で指定します。

-  [ int08 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int06]で指定した変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int08 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

OrbitalGeneral指定ファイル
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math:: |\phi_{\rm pair} \rangle = \left[\sum_{i, j=1}^{N_s} \sum_{\sigma_1, \sigma_2}f_{i\sigma_1 j \sigma_2}c_{i\sigma_1}^{\dagger}c_{j\sigma_2}^{\dagger} \right]^{N/2}|0 \rangle

で表されるペア軌道の設定を行います。指定するパラメータはサイト番号 :math:`i, j`,
スピン :math:`\sigma_1, \sigma_2` と変分パラメータの種類を設定します。 :math:`i+\sigma_1 N_s < j+\sigma_2 N_s` (:math:`\sigma=0 ,1`)を満たすように指定する必要があります。以下にファイル例を記載します。

::

    ====================================
    NOrbitalIdx 255
    ComplexType 0
    ====================================
    ====================================
       0  0  0  1  0
       0  0  1  1  1
     (continue...)
      14  0  15 1 253
      15  0  15  1  254
       0    1
       1    1
    (continue...)
      253   1
      254    1

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、 :math:`N_{\rm o}` は変分パラメータの種類の数)。
変分パラメータの総数 :math:`N_p` は :math:`i+\sigma_1 N_s < j+\sigma_2 N_s` (:math:`\sigma=0 ,1`)を満たすペアの総数に対応し、
:math:`S_z=0` の場合は :math:`N_p=N_s^2` 、 :math:`S_z` 非保存の場合は :math:`N_p=2N_s^2-N_s` 個となります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3行: [string02] [int02]

-  4-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_p`)行:
   [int03] [int04] [int05] [int06] [int07] [int08]

-  (6+ :math:`N_p`) - (5+ :math:`N_p+N_{\rm o}`)行：[int09] [int10]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   変分パラメータのセット総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 変分パラメータのセット総数を指定します。

-  [ string02 ]

   **形式 :** string型 (空白不可)

   **説明 :**
   変分パラメータの型を指定するためのキーワード名を指定します(任意)。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの型を指定します。0が実数、1が複素数に対応します。

-  [ int03 ], [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int04 ], [ int06 ]

   **形式 :** int型 (空白不可)

   **説明 :** スピンを指定する整数。0が :math:`\uparrow` スピン,
   1が :math:`\downarrow` スピンに対応します。

-  [ int07 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの種類を表します。0以上[int01]未満で指定します。

-  [ int08 ]

   **形式 :** int型

   **説明 :**
   反周期境界条件モードがON( ``ModPara`` ファイルで ``NMPTrans`` が負の場合に有効)の場合、変分パラメータ :math:`f_{ij}` の番号の他に符号を反転するか否かを直接指定する。 [ int08 ] = :math:`\pm1` により符号を指定する。反周期境界条件モードがOFFの場合は省略可能。
   反周期境界条件モードがONの場合は全行で必須です。

-  [ int09 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   変分パラメータの種類を表します(最適化有無の設定用)。0以上[int01]未満で指定します。

-  [ int10 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   [int06]で指定した変分パラメータの最適化有無を設定します。最適化する場合は1、最適化しない場合は0とします。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの種類の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int10 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

-  反周期境界条件モード（``NMPTrans`` が負）では、各pair行を読む時点で
   次を検査し、満たさない場合はエラー終了します（``NGrandCanonical`` の
   値やBackFlowの有無によらず共通）。各行がちょうど6個の整数であること
   （欠落・余剰列や小数・整数範囲外の値は不可）、サイト番号が0以上
   ``Nsite`` 未満、スピンが0または1、変分パラメータ番号が0以上[int01]未満、
   符号[int08]が :math:`\pm1`、:math:`i+\sigma_1 N_s < j+\sigma_2 N_s`
   であること、および各pairがちょうど1回ずつ現れること（重複・欠落行や
   空行は不可）。続く最適化指定の行も、各行がちょうど2個の整数
   [int09] [int10] であり、[int09]が0以上[int01]未満で各値がちょうど1回
   現れ（順序は任意）、[int10]が0または1であることを検査し、その後には
   空行以外を置けません。周期境界条件モードの読み込み（5列または6列）は
   変わりません。

TransSym指定ファイル(qptransidx.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

運動量射影 :math:`{\cal L}_K=\frac{1}{N_s}\sum_{{\boldsymbol R}}e^{i {\boldsymbol K} \cdot{\boldsymbol R} } \hat{T}_{\boldsymbol R}` と格子対称性射影 :math:`{\cal L}_P=\sum_{\alpha}p_{\alpha} \hat{G}_{\alpha}` について、重みとサイト番号に関する指定を行います。射影するパターンは :math:`(\alpha, {\boldsymbol R})` で指定されます。射影を行わない場合も重み1.0
で“恒等演算”を指定してください。 以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_s` はサイト数、 :math:`N_{\rm TS}` は射影演算子の種類の総数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_{\rm TS}`)行: [int02] [double01] [double02]

-  (6+ :math:`N_{\rm TS}`) -
   (5+ :math:`(N_s+1) \times N_{\rm TS}`)行：[int03] [int04] [int05] [int06]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** キーワードは ``NQPTrans`` と指定します（大文字・小文字を区別します）。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 射影パターンの総数を指定します。
   正の値を指定し、``ModPara`` の ``abs(NMPTrans)`` 以上でなければなりません。
   実際に使うのは先頭 ``abs(NMPTrans)`` 個です。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   射影パターン :math:`(\alpha, {\boldsymbol R})` を指定する整数。0以上
   [ int01 ] 未満で指定します。

-  [ double01 ]

   **形式 :** double型 (空白不可)

   **説明 :**
   射影パターン :math:`(\alpha, {\boldsymbol R})` の重み :math:`p_{\alpha}\cos ({\boldsymbol K}\cdot {\boldsymbol R})` の実部を指定します。

-  [ double02 ]

   **形式 :** double型

   **説明 :**
   射影パターン :math:`(\alpha, {\boldsymbol R})` の重み :math:`p_{\alpha}\exp (i{\boldsymbol K}\cdot {\boldsymbol R})` の虚部を指定します。

-  [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   射影パターン :math:`(\alpha, {\boldsymbol R})` を指定する整数。0以上
   [ int01 ] 未満で指定します。

-  [ int04 ], [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。 [ int03 ] で指定した並進・点群移動をサイト番号 [ int04 ] に作用させた場合の行き先が、サイト番号 [ int05 ] となるように設定します。

-  [ int06 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   反周期境界条件モードがON( ``ModPara`` ファイルで ``NMPTrans`` が負の場合に有効)の場合、並進演算で生成消滅演算子の符号が反転するか否かを直接指定する。 [ int06 ] = :math:`\pm1` により符号を指定する。反周期境界条件モードがOFFの場合は省略可能。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている射影パターンの総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int06 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

.. _InputParam:

変分パラメータ初期値指定ファイル
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

各変分パラメータの初期値を設定することが可能です。
変分パラメータの種類は :ref:`InputFileList` において
``InGutzwiller``, ``InJastrow``, ``InSpinJastrow``, ``InDH2``, ``InDH4``,  ``InGeneralRBM_PhysLayer``, ``InGeneralRBM_HiddenLayer``, ``InGeneralRBM_PhysHidden``, ``InOrbital``,
``InOrbitalAntiParallel``, ``InOrbitalParallel``, ``InOrbitalGeneral``
をキーワードとして指定することで区別します。なお、ファイルフォーマットは全て共通です。
以下、 ``InJastrow`` ファイルの例を記載します。
``InSpinJastrow`` では2行目にスピンJastrow変分パラメータ数を指定します
(例: ``NSpinJastrowIdx``)。
``InGutzwiller``、``InJastrow``、``InSpinJastrow`` の虚部欄は 0 とします。
``vmc.out`` に渡す再開ファイルでも、この3因子の虚部欄は 0 とします。
ペア軌道には複素数を指定できます。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります( :math:`N_v` は変分パラメータの種類の総数)。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6 - (5+ :math:`N_v`)行: [int02] [double01] [double02]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** 変分パラメータ総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 変分パラメータ総数を指定します。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :** 変分パラメータの種類を指定する整数。0以上
   [ int01 ] で指定します。

-  [ double01 ]

   **形式 :** double型 (空白不可)

   **説明 :** 変分パラメータの初期値の実部を与えます。

-  [ double02 ] **形式 :** double型 (空白不可)

   **説明 :** 変分パラメータの初期値の虚部を与えます。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

- RBM相関因子のインプット機能は、現バージョンではベータ版です。今後のバージョンアップにより、ファイル形式や実装が変更される可能性があります。本機能を使用する際は、十分な検証を行ってください。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている変分パラメータの総数が異なる場合はエラー終了します。

OneBodyG指定ファイル(greenone.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

計算・出力する一体グリーン関数 :math:`\langle c_{i\sigma_1}^{\dagger}c_{j\sigma_2}\rangle` を指定します。以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降: [int02]  [int03]  [int04]  [int05]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** 一体グリーン関数成分総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 一体グリーン関数成分の総数を指定します。

-  [ int02 ], [ int04 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int03 ], [ int05 ]

   **形式 :** int型 (空白不可)

   | **説明 :** スピンを指定する整数。
   | 0: アップスピン
   | 1: ダウンスピン
   | を選択することが出来ます。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている一体グリーン関数成分の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int05 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

TwoBodyG指定ファイル(greentwo.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

計算・出力する二体グリーン関数 :math:`\langle c_{i\sigma_1}^{\dagger}c_{j\sigma_2}c_{k\sigma_3}^{\dagger}c_{l\sigma_4}\rangle` を指定します。
以下にファイル例を記載します。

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
        …

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降:
   [int02]  [int03]  [int04]  [int05]  [int06]  [int07]  [int08]  [int09]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** 二体グリーン関数成分総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 二体グリーン関数成分の総数を指定します。

-  [ int02 ], [ int04 ],
   [ int06 ], [ int08 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int03 ], [ int05 ],
   [ int07 ], [ int09 ]

   **形式 :** int型 (空白不可)

   | **説明 :** スピンを指定する整数。
   | 0: アップスピン
   | 1: ダウンスピン
   | を選択することが出来ます。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている二体グリーン関数成分の総数が異なる場合はエラー終了します。

-  [ int02 ]-[ int09 ] を指定する際、範囲外の整数を指定した場合はエラー終了します。

.. [3]
   使用メモリ量が、 :math:`O(N_\text{p}^2)` から
   :math:`O(N_\text{p}^2) + O(N_\text{p}N_\text{MCS})` になります。

.. [4]
   使用メモリ量は、 :math:`O(N_\text{p}) + O(N_\text{p}N_\text{MCS})`
   です。

NBodyG指定ファイル(nbodyg.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

計算・出力する :math:`N` 体相関関数
:math:`\langle \prod_{a=1}^{N} c_{i_a\sigma_a}^{\dagger} c_{j_a\tau_a} \rangle`
を指定します。以下にファイル例を記載します。

::

    =============================================
    NNBodyG        3
    =============================================
    ======== NBodyG correlation functions =======
    =============================================
        1     0     0     0     0
        2     0     0     0     0     1     1     1     1
        3     0     0     0     0     1     0     1     0     2     1     2     1

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降:
   [N] [i_1] [sigma_1] [j_1] [tau_1] ... [i_N] [sigma_N] [j_N] [tau_N]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** :math:`N` 体相関関数成分総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** :math:`N` 体相関関数成分の総数を指定します。

-  [ N ]

   **形式 :** int型 (空白不可)

   **説明 :** 相関関数の次数を指定します。正の整数である必要があります。

-  [ i_a ], [ j_a ]

   **形式 :** int型 (空白不可)

   **説明 :** サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ sigma_a ], [ tau_a ]

   **形式 :** int型 (空白不可)

   | **説明 :** スピンを指定する整数。
   | 0: アップスピン
   | 1: ダウンスピン。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  [ int01 ] と定義されている :math:`N` 体相関関数成分の総数が異なる場合はエラー終了します。

-  各成分行は :math:`1 + 4N` 個の整数を持つ必要があります。

-  サイト番号またはスピン番号に範囲外の整数を指定した場合はエラー終了します。

-  スピンを変える因子 :math:`\sigma_a \neq \tau_a` は orbital-general モードと
   反平行grand-canonical modeで指定できます。後者では :math:`S^z` を変える項も
   受け付け、その期待値は0になります。
   それ以外のモードでは各因子が :math:`\sigma_a = \tau_a` を満たす必要があります。

-  本出力はBackFlowの有無によらず物理量計算で使用できます。BackFlow
   :math:`N` 体測定では複素変分パラメータと ``NLanczosMode=0`` が必要です。
   FSZ BackFlowではさらに ``reweight=0`` が必要です。非FSZのBackFlowは
   ``reweight=1`` を受理し、測定のreweighting factorを ``NBodyG`` にも
   掛けます。real BackFlow :math:`N` 体kernelと
   Lanczos補正付き ``ls_NBodyG`` 出力は未実装です。

-  通常の ``Orbital`` / ``OrbitalAntiParallel`` BackFlowでは全因子が
   スピンを保存する必要があります。``OrbitalGeneral`` / FSZで
   スピンを変える因子を使用できるのは ``2Sz=-1`` の場合だけです。

-  入力次数には任意の正の整数を指定できます。縮約後、non-FSZ BackFlowは
   実効次数1をone-body kernelへdispatchし、実効次数2以上ではcandidate状態を
   完全に再構築します。BF-FSZは検証済みの次数1/2 dispatchを使用し、
   それより高い次数を再構築します。真正な実効次数3以上では、残った各成分ごとに
   BackFlow Slater/Pfaffianを完全構築する計算量が必要です。

-  出力ファイル名は従来どおり ``xxx_NBodyG_%03d.dat`` です。


AnomalousTerm・AnomalousG指定ファイル
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``AnomalousTerm`` はgrand-canonical Hamiltonianへpair生成・消滅項を追加し、
``AnomalousG`` は物理量計算で対応する期待値を選択します。複素係数を持つ
Hermitian pairと4つの測定行を指定する完全な例を次に示します。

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

ファイル形式
^^^^^^^^^^^^

-  2行目に ``NAnomalousTerm N`` または ``NAnomalousG N`` を指定します。
   ``N`` は0以上 ``INT_MAX`` 以下の整数で、実際のdata行数と一致する必要があります。

-  ``AnomalousTerm`` のdata行は
   ``type s1 spin1 s2 spin2 Re Im``、``AnomalousG`` のdata行は
   ``type s1 spin1 s2 spin2`` です。各行は規定数ちょうどのfieldを持つ必要があり、
   余剰tokenは入力errorです。Hamiltonian係数には有限値だけを指定できます。
   header 5行より後の空行と ``#`` で始まる行は、HPhiや ``NBodyInterAll`` と同様に
   読み飛ばします。

-  ``type=1`` は
   :math:`c_{s_1\,\mathrm{spin}_1}^{\dagger}c_{s_2\,\mathrm{spin}_2}^{\dagger}`、
   ``type=0`` は
   :math:`c_{s_1\,\mathrm{spin}_1}c_{s_2\,\mathrm{spin}_2}` を表します。
   どちらも右側の第2演算子を先に作用させます。site番号は0以上 ``Nsite`` 未満、
   spin番号は0（up）または1（down）です。同じfermion演算子を1つのpair内で
   重複指定することはできません。

Hermiticityとmode制約
^^^^^^^^^^^^^^^^^^^^^^

-  ``NAnomalousTerm`` は偶数である必要があります。隣接する2行ごとに、indexを転置し、
   ``type`` を反転し、係数を複素共役にしてください。係数の許容差は ``1e-12`` です。
   したがって上記例の2行目は1行目のHermitian共役であり、対応する2行を離したり
   並べ替えたりすることはできません。

-  いずれかのkeywordを指定した場合、明示的なcount 0を含めて
   ``NGrandCanonical=1`` が必要です。``AnomalousTerm`` は
   ``NVMCCalMode=0`` と1の両方で指定できます。``AnomalousG`` は
   ``NVMCCalMode=1`` 専用で、mode 0でkeywordを指定すると入力errorになります。

-  grand-canonical samplingは偶数粒子数sectorを対象とし、``NGrandCanonical`` の
   制約を継承します。複素変分パラメータが必要で、real-only GC、RBM、BackFlow、
   Lanczos経路は引き続き非対応です。一般pair（``OrbitalGeneral``）では任意の
   spinの組合せを指定できます。反平行pair（``OrbitalAntiParallel`` / ``Orbital``
   のみ、``2Sz=0``）では、係数が0でない ``AnomalousTerm`` のpairは上下spinの
   演算子の組である必要があります。``AnomalousG`` の行は任意のspinを指定でき、
   同スピンの行の期待値は0になります。


Twist指定ファイル(twist.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

計算・出力するTwist演算子 :math:`P^{(\alpha)} = \langle \exp ( i 2\pi \sum_{i\sigma} \sum_{\mu=x,y,z} c^{(\alpha)\mu }_{i\sigma } \mu_{i} n_{i\sigma} ) \rangle` を指定します。位置演算子 :math:`\mu_i` はLattice指定ファイル(lattice.def)で定義します。
以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降:
   [int02]  [int03]  [int04]  [double01]  [double02]  [double03]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** Twist演算子の総数のキーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** Twist演算子の総数を指定します。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   Twist演算子の番号 :math:`\alpha` を指定する整数。0以上 [ int01 ] 未満で指定します。

-  [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int04 ]

   **形式 :** int型 (空白不可)

   | **説明 :** スピンを指定する整数。
   | 0: アップスピン
   | 1: ダウンスピン
   | を選択することが出来ます。

-  [ double01 ], [ double02 ],
   [ double03 ]

   **形式 :** double型 (空白不可)

   **説明 :** 各座標方向 :math:`\mu = x, y, z` に対応するTwist成分
   :math:`c^{(\alpha)\mu}_{i\sigma}` を指定します。 :math:`x` 方向成分を [ double01 ]、 :math:`y` 方向成分を [ double02 ]、 :math:`z` 方向成分を [ double03 ] に指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  各Twist演算子を指定するにあたり、全てのサイト・スピンの組み合わせを指定する必要があります。

Lattice指定ファイル(lattice.def)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

サイト番号 :math:`i` に対応する位置演算子 :math:`\mu_i` とユニットセル内の軌道番号を定義します。
以下にファイル例を記載します。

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

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1行: ヘッダ(何が書かれても問題ありません)。

-  2行: [string01] [int01] [int02]  [int03]  [int04]

-  3-5行: ヘッダ(何が書かれても問題ありません)。

-  6行以降:
   [int05]  [int06]  [int07]  [int08]  [int09]

パラメータ
^^^^^^^^^^

-  [ string01 ]

   **形式 :** string型 (空白不可)

   **説明 :** キーワード名を指定します(任意)。

-  [ int01 ]

   **形式 :** int型 (空白不可)

   **説明 :** 位置演算子 :math:`\mu` の :math:`x` 方向の最大値を指定します。

-  [ int02 ]

   **形式 :** int型 (空白不可)

   **説明 :** 位置演算子 :math:`\mu` の :math:`y` 方向の最大値を指定します。

-  [ int03 ]

   **形式 :** int型 (空白不可)

   **説明 :** 位置演算子 :math:`\mu` の :math:`z` 方向の最大値を指定します。

-  [ int04 ]

   **形式 :** int型 (空白不可)

   | **説明 :** ユニットセル内の軌道数を指定します。

-  [ int05 ]

   **形式 :** int型 (空白不可)

   **説明 :**
   サイト番号を指定する整数。0以上 ``Nsite`` 未満で指定します。

-  [ int06 ], [ int07 ],
   [ int08 ]

   **形式 :** int型 (空白不可)

   **説明 :** サイト番号 [ int05 ] に対応するユニットセル位置演算子 :math:`\mu_i` の各座標方向 :math:`\mu = x, y, z` の値を指定します。 :math:`x, y, z` 方向成分をそれぞれ 0以上かつ [ int01 ], [ int02 ], [ int03 ] 未満で指定します。

-  [ int09 ]

   **形式 :** int型 (空白不可)

   **説明 :** サイト番号 [ int05 ] に対応するユニットセル内の軌道番号を指定します。0以上 [ int04 ] 未満で指定します。この値はスピン自由度ではありません。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行う為、ヘッダの省略はできません。

-  全てのサイト番号を指定する必要があります。

-  各行は 1 つのサイトの格子座標を指定します。アップスピン・ダウンスピンに
   対して lattice.def の行を重複して指定しないでください。スピンに依存する
   twist 成分は twist.def で指定します。

-  通常の lattice.def は各サイトに対して 1 つの座標を指定する形式なので、
   ``[int01] * [int02] * [int03] * [int04]`` (すなわち
   ``Nx * Ny * Nz * Norb``) は通常 ``Nsite`` と一致します。一致しない場合も
   互換性のため計算は継続しますが、 warning が出力されます。その場合は
   lattice.def の座標と twist.def の位相が意図した幾何を表すように設定してください。

-  各サイト番号は一度だけ指定する必要があります。
   重複や欠番は入力エラーとして拒否されます。
