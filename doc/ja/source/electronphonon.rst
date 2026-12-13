.. include:: ../../bib/ref.txt

.. _electronphonon:

電子–格子結合（Holstein 型）
============================

電子の密度と格子の変位が線形に結合した模型（Holstein 型）を、エキスパートモードで計算できます。
格子は調和振動子の集まりとして扱い、変分波動関数は電子の対波動関数、振動子ごとの波動関数、
電子と変位の相関因子の積です :ref:`[Ohgoe-Imada 2014] <electronphonon_ref>` 。

この機能は、入力ファイル指定用ファイル(namelist.def)に ``PhononOmega`` を書くと有効になります。
書かなければ従来どおりの計算で、結果は変わりません。スタンダードモードには対応していません。

模型と単位
----------

.. math::

   H = H_{\rm el}
     + \sum_{k} \frac{\omega_k}{2}\left(-\frac{\partial^2}{\partial q_k^2} + q_k^2 - 1\right)
     + \sum_{r,i} g_{ri}\, x_r\, n_i - \sum_{r} s_r\, x_r ,
   \qquad x_r = \sum_{k} T_{kr}\, q_k

-  :math:`H_{\rm el}` は電子のハミルトニアンです。使える項は ``Trans`` （実数でスピンを変えないもの）、
   ``CoulombIntra`` 、 ``CoulombInter`` 、 ``Hund`` です。

-  :math:`q_k` は基準振動 :math:`k` の無次元の座標です。振動子の質量を :math:`M` 、振動数を
   :math:`\omega` 、物理的な座標を :math:`Q` とすると :math:`q = \sqrt{M\omega}\,Q` で、
   生成消滅演算子では :math:`q = (b + b^{\dagger})/\sqrt{2}` です。括弧の中は
   :math:`\omega_k b_k^{\dagger} b_k` に等しく、 **エネルギーは振動子の零点エネルギーを含みません** 。
   零点エネルギーを含む値と比べるときは :math:`\sum_k \omega_k/2` を足してください。

-  :math:`x_r` は、結合と物理量の計算に使う変位です。 ``PhononFT`` で指定する :math:`T_{kr}` で
   :math:`q_k` から作ります。 :math:`T` を単位行列にすれば :math:`x_r = q_r` です。基準振動の数と変位の数は同じです。

-  :math:`n_i = n_{i\uparrow} + n_{i\downarrow}` はサイト :math:`i` の電子数です。

-  プログラムは :math:`T_{kr}` 、 :math:`g_{ri}` 、 :math:`s_r` を与えられたとおりに使います。
   単位の換算は入力を作る側で行ってください。文献でよく使われる形との対応は次のとおりです。

   .. list-table::
      :widths: 50 15 35
      :header-rows: 1

      * - 文献の形
        - :math:`T`
        - 入力する値
      * - :math:`-g_{\rm p}\sum_i (b_i^{\dagger}+b_i)\,n_i + \omega\sum_i b_i^{\dagger}b_i`
        - 単位行列
        - :math:`g_{ii} = -\sqrt{2}\,g_{\rm p}`
      * - :math:`g\sum_i X_i n_i + \sum_i \left(P_i^2/2M + M\Omega^2 X_i^2/2\right)`
        - 単位行列
        - :math:`g_{ii} = g/\sqrt{M\Omega}`

波動関数
--------

.. math::

   \Psi(x_{\rm el}, q) = \Psi_{\rm el}(x_{\rm el})
     \prod_{k} \phi_k(q_k)\,
     \exp\left[\sum_{i,r} \alpha_{ir}\, n_i\, x_r + \sum_{r} \beta_r\, x_r\right],
   \qquad
   \phi_k(q) = e^{-q^2/2} \sum_{n=0}^{N_k} c_{kn}\, \tilde{H}_n(q)

ここで :math:`\Psi_{\rm el}` は従来の電子の波動関数（実数の対波動関数、Gutzwiller・Jastrow 因子、量子数射影）、
:math:`\tilde{H}_n = H_n/\sqrt{2^n n!}` は規格化した Hermite 多項式です。
変分パラメータは :math:`c_{kn}` （ ``PhononCoeff`` ）、 :math:`\alpha_{ir}` （ ``ElePhProj`` ）、
:math:`\beta_r` （ ``ElePhProjAux`` ）で、すべて実数です。変分パラメータの並びでは、電子のパラメータのあとに
この順で入ります。

-  各基準振動は :math:`n=0` と :math:`n=1` の係数を必ず持ちます。結合の無い Gaussian にするときは、
   最高次数を1にして :math:`c_{k1}=0` を固定してください。

-  :math:`c_{kn}` 全体の大きさは波動関数を変えないので、 :math:`c_{k0}` を1に固定し、残りを最適化するのが簡単です。

-  電子数が決まっているので、 :math:`\alpha_{ir}` を全サイトで一様にずらす変化は :math:`\beta_r` で打ち消せます。
   両方を最適化しても計算はできますが、一方を固定しておくと結果が読みやすくなります。

-  量子数射影（ ``NSPGaussLeg`` 、 ``NMPTrans`` ）は電子の対波動関数に作用します。振動子の座標は変換しません。

入力ファイル
------------

どのファイルも、先頭の5行がヘッダで、2行目に ``ラベル 個数`` を書きます（ラベルは任意の文字列です）。
番号はすべて0から始まります。数値の行は決まった数の列だけを持ち、余分な列や行、数値でない値があると
入力エラーになります。

.. list-table::
   :widths: 18 20 30 32
   :header-rows: 1

   * - キーワード
     - 個数
     - データの行
     - 説明
   * - PhononOmega
     - 基準振動の数
     - ``k`` ``omega``
     - 必須です。振動数 :math:`\omega_k` （正の値）。
   * - PhononFT
     - 基準振動の数の2乗
     - ``k`` ``r`` ``T``
     - 必須です。 :math:`T_{kr}` 。すべての組を1回ずつ書きます。
   * - PhononCoeff
     - 係数の総数
     - ``k`` ``n`` ``idx`` 、続けて ``idx`` ``フラグ``
     - 必須です。 :math:`c_{kn}` の番号と最適化のフラグ。番号は :math:`k` の小さい順に、 :math:`n=0` から続けて振ります。
   * - EPCoupling
     - 行の数
     - ``r`` ``i`` ``g``
     - 結合 :math:`g_{ri}` 。書かない組は0です。同じ組は1回だけ書けます。
   * - PhononShift
     - 基準振動の数
     - ``r`` ``s``
     - :math:`s_r` 。キーワードが無ければ0です。
   * - ElePhProj
     - :math:`\alpha` の個数
     - ``i`` ``r`` ``idx`` 、続けて ``idx`` ``フラグ``
     - :math:`\alpha_{ir}` の番号と最適化のフラグ。すべての組を1回ずつ書きます。複数の組に同じ番号を付けられます。キーワードが無ければ :math:`\alpha` は使いません。
   * - ElePhProjAux
     - :math:`\beta` の個数
     - ``r`` ``idx`` 、続けて ``idx`` ``フラグ``
     - :math:`\beta_r` の番号と最適化のフラグ。キーワードが無ければ :math:`\beta` は使いません。
   * - XiNj
     - 行の数
     - ``出力番号`` ``r`` ``i``
     - 測定する :math:`\langle x_r n_i \rangle` 。
   * - XiXj
     - 行の数
     - ``出力番号`` ``r`` ``r'``
     - 測定する :math:`\langle x_r x_{r'} \rangle` 。
   * - InPhononCoeff
     - PhononCoeff と同じ
     - ``idx`` ``実部`` ``虚部``
     - :math:`c_{kn}` の初期値（下の「初期値と再開」）。
   * - InElePhProj
     - :math:`\alpha` と :math:`\beta` の個数の和
     - ``idx`` ``実部`` ``虚部``
     - :math:`\alpha` 、続けて :math:`\beta` の初期値。

最適化のフラグは、1が最適化、0が固定です。

2サイト、基準振動2個（最高次数1）の例を示します。この例では :math:`\alpha` を、同じサイト（番号0）と
隣のサイト（番号1）の2個にまとめています。

namelist.def に足す行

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

ModPara ファイルには次のパラメータを書けます。

-  ``DPhononSigma``

   **形式 :** double型 (デフォルト値: 1.5)

   **説明 :** 振動子の座標を更新するときの提案の幅です。座標 :math:`q_k` の新しい値は、そのときの電子配置での
   波動関数の Gaussian 部分の中心（ :math:`\alpha` と :math:`\beta` で決まる値）のまわりに、この幅の正規分布から選びます。
   提案は中心から :math:`6.66 \times` ``DPhononSigma`` までしか届かないので、最高次数 :math:`N` の Hermite 関数の
   広がりに届くように、 :math:`(\sqrt{2N+1}+3)/6.66` 以上の値が必要です（ :math:`N=1` で0.711、 :math:`N=40` で1.80）。
   これより小さいと入力エラーになります。デフォルト値は、最高次数が23までならこの条件を満たします。

振動子の座標の更新は、電子の更新と交互に行います。1サンプルあたりの提案の回数は
``NVMCInterval`` :math:`\times` （基準振動の数）です。

初期値と再開
------------

-  何も指定しないときの初期値は、 :math:`c_{k0}=1` 、ほかの :math:`c_{kn}` と :math:`\alpha` 、 :math:`\beta` が0です。

-  最適化で出力される ``***_opt.dat`` をコマンドラインで渡すと（ ``vmc.out -e namelist.def output/zqp_opt.dat`` ）、
   電子のパラメータと一緒に読み込まれます。物理量の計算（ ``NVMCCalMode = 1`` ）へは、この方法でパラメータを渡します。

-  ``InPhononCoeff`` と ``InElePhProj`` で、最適化が出力する個別のファイル
   （ ``***_phonon_coeff_opt.dat`` 、 ``***_eleph_proj_opt.dat`` ）を初期値として読めます。
   書式は ``InGutzwiller`` などと同じです。すべての番号を1回ずつ書き、虚部は0にします。行の順番は自由です。
   ``InElePhProj`` の番号は、 :math:`\alpha` が ``ElePhProj`` の番号、 :math:`\beta` が
   （ :math:`\alpha` の個数）＋（ ``ElePhProjAux`` の番号）です。
   コマンドラインで ``***_opt.dat`` も渡したときは、それを読んだあとに、これらのファイルの値で置き換えます。

-  電子–格子結合の無い計算で最適化した電子の状態から始めるときは、その計算の ``***_orbital_opt.dat``
   などを ``InOrbital`` などで渡してください。振動子のパラメータは上の初期値から始まります。
   結合の無い計算の ``***_opt.dat`` は、パラメータの個数が違うので渡せません。

出力ファイル
------------

.. list-table::
   :widths: 35 65
   :header-rows: 1

   * - ファイル名
     - 内容
   * - xxx_out_yyy.dat
     - エネルギー（零点エネルギーを除く）と分散。振動子と結合の寄与を含みます。
   * - xxx_phonon_x_yyy.dat
     - ``r`` :math:`\langle x_r \rangle` 。物理量の計算で、すべての変位について出力します。
   * - xxx_xinj_yyy.dat
     - ``r`` ``i`` :math:`\langle x_r n_i \rangle` 。 ``XiNj`` で指定した組。
   * - xxx_xixj_yyy.dat
     - ``r`` ``r'`` :math:`\langle x_r x_{r'} \rangle` 。 ``XiXj`` で指定した組。
   * - \*\*\*_phonon_coeff_opt.dat
     - 最適化した :math:`c_{kn}` 。 ``NSROptItrSmp`` が2以上のときに出力します。
   * - \*\*\*_eleph_proj_opt.dat
     - 最適化した :math:`\alpha` 、続けて :math:`\beta` 。 ``NSROptItrSmp`` が2以上のときに出力します。
   * - xxx_time_zzz.dat
     - 従来の行の次に、振動子の座標の更新の受理率と提案の回数を出力します。

一体・二体のグリーン関数（ ``OneBodyG`` 、 ``TwoBodyG`` ）は、電子と変位の相関因子を含めて計算します。
``***_opt.dat`` と ``xxx_var_zzz.dat`` には、振動子のパラメータも並びます。

使える範囲
----------

次の条件で使えます。条件から外れる設定は、入力を読んだ段階でエラーになります。

-  変分パラメータが実数で、粒子数が決まっていて、 :math:`S_z` を保存する計算（ ``Orbital`` または
   ``OrbitalAntiParallel`` ）。局在スピンは扱えません。

-  電子の更新は ``NExUpdatePath`` が0または1。

-  最適化（ ``NVMCCalMode = 0`` ）と物理量の計算（ ``NVMCCalMode = 1`` ）。SR 法は直接解法（ ``NStore`` 0・1）と
   CG 法（ ``NSRCG`` 1・2）のどちらも使えます。

-  MPI 並列。 ``NSplitSize`` が2以上の計算、複数の入力を同時に計算する ``-m`` オプションにも対応しています。

-  ``reweight`` 、パラメータのバイナリ出力（ ``-b`` ）、 ``OutputDir`` 。

使えないものは次のとおりです。

-  複素数の変分パラメータ、 ``OrbitalGeneral`` 、 ``OrbitalParallel`` 、 ``NGrandCanonical`` 、BackFlow、RBM、
   ``Twist`` 、 ``OptTrans`` の最適化、Lanczos 法、 ``InUpdateWeight`` 。

-  ``Exchange`` 、 ``PairHop`` 、 ``InterAll`` 、 ``NBodyInterAll`` 、 ``AnomalousTerm`` 、 ``NBodyG`` 、
   ``AnomalousG`` 、スピンを反転する ``Trans`` 。

-  Pfaffian のブロック更新を有効にしたビルド（CMake の ``PFAFFIAN_BLOCKED=ON`` ）。この機能を使うときは
   ``PFAFFIAN_BLOCKED=OFF`` （デフォルト）でビルドしてください。

-  変位とホッピングが結合する模型（SSH 型）と、二体の電子–変位相関因子。

警告
----

計算の途中で次の警告が標準エラー出力に出ることがあります。どちらも計算は続きます。
1種類につき最初の5回だけ行を出し、計算の終わりに、何回中何回あったかを出します。

-  ``sampling N: fewer than 0.001 of the updates were accepted ...``

   1回のサンプリングで、電子の更新、または振動子の座標の更新の受理率が0.001未満だったマルコフ鎖があります。
   その回の平均は信頼できません。電子側は、 :math:`\alpha` が大きくなって電子配置が動けなくなっていることが
   考えられます。振動子側は、 ``DPhononSigma`` が波動関数の幅から大きく外れていることが考えられます。
   受理率は ``xxx_time_zzz.dat`` でも確認できます。

-  ``SR update N: DSROptRedCut = ... removed A of the B optimized parameters ...``

   SR 法の更新で、最適化するパラメータの半分より多くが ``DSROptRedCut`` によって更新から外れました。
   振動子のパラメータは、重なり行列の対角成分の大きさが電子のパラメータと大きく違うことがあり、
   デフォルト値（0.001）では大半が更新から外れて、最適化が途中で止まることがあります。
   外れた個数は ``xxx_SRinfo.dat`` の4列目に出ます。

計算の進め方
------------

-  **DSROptRedCut**　上の警告が続くときは、 ``DSROptRedCut`` を小さくしてください。4サイトの例では、
   :math:`10^{-10}` にするとエネルギーが 0.03〜0.3 下がりました。小さくしすぎると、サンプリングが悪いときに
   SR 法の行列が正定値でなくなって計算が止まることがあります（ ``StcOpt info=...`` ）。そのときは
   :math:`10^{-6}` 程度に戻すか、初期値を変えてください。

-  **結合が強いとき**　結合の無い状態から最適化を始めると、エネルギーの高い別の極小に止まることがあります。
   弱い結合で最適化した結果（ ``***_opt.dat`` ）を初期値にして、結合を少しずつ強くしてください。

-  **CG 法の反復の上限**　 ``NSROptCGMaxIter`` のデフォルト値はパラメータの個数です。パラメータが数十個の
   小さな系では、この回数で収束せずに止まることがあります。そのときは ``NSROptCGMaxIter`` を大きくしてください。

-  **一様な変位**　結合が :math:`g\sum_i x_i n_i` の形のとき、一様な変位は電子の総数にしか結合しません。
   ``PhononShift`` に :math:`g \times` （1サイトあたりの平均の電子数）を入れると、座標が0のまわりに収まり、
   少ない次数の Hermite 展開で表せます。エネルギーは定数だけずれます。

-  **静的な変位**　電荷秩序のように格子が静的にひずむ状態は、 :math:`\beta_r` で表すと安定に計算できます。

-  **提案の幅**　受理率だけで判断せず、幅を変えてエネルギーと :math:`\langle x \rangle` 、
   :math:`\langle x^2 \rangle` が変わらないことを確かめてください。

.. _electronphonon_ref:

参考文献
--------

[Ohgoe-Imada 2014] T. Ohgoe and M. Imada, Phys. Rev. B **89**, 195139 (2014).
