.. include:: ../../bib/ref.txt

.. _electronphonon:

電子–格子結合（Holstein 型・SSH 型）
========================================

エキスパートモードで、電子密度と変位の結合（Holstein 型）と、ホッピングと変位の結合（SSH 型）を計算できます。両者を同時に指定できます。
格子の基準となる調和振動子に、変位の二次・四次のポテンシャルを加えられます。
変分波動関数は電子の対波動関数、振動子ごとの波動関数、
電子と変位の相関因子の積です :ref:`[Ohgoe-Imada 2014] <electronphonon_ref>` 。

この機能は、入力ファイル指定用ファイル(namelist.def)に ``PhononOmega`` を書くと有効になります。
書かなければ従来どおりの計算で、結果は変わりません。スタンダードモードには対応していません。

模型と単位
----------

.. math::

   H = H_{\rm el}
     + \sum_{k} \frac{\omega_k}{2}\left(-\frac{\partial^2}{\partial q_k^2} + q_k^2 - 1\right)
     + \sum_{r,i} g_{ri}\, x_r\, n_i - \sum_{r} s_r\, x_r + \Delta V + H_{\rm SSH} ,
   \qquad x_r = \sum_{k} T_{kr}\, q_k

-  :math:`H_{\rm SSH}` は ``OffDiagEPCoupling`` で指定するホッピングの変調です。省略すると0です。

-  :math:`\Delta V=\sum_r (\delta a_r x_r^2 + b_r x_r^4)` は
   ``PhononAnharmonic`` で指定する補正です。省略すると0です。

-  :math:`H_{\rm el}` は電子のハミルトニアンです。使える項は ``Trans`` （実数でスピンを変えないもの）、
   ``CoulombIntra`` 、 ``CoulombInter`` 、 ``Hund`` です。

-  :math:`q_k` は基準振動 :math:`k` の無次元の座標です。振動子の質量を :math:`M` 、振動数を
   :math:`\omega` 、物理的な座標を :math:`Q` とすると :math:`q = \sqrt{M\omega}\,Q` で、
   生成消滅演算子では :math:`q = (b + b^{\dagger})/\sqrt{2}` です。振動子の項は、係数 :math:`\omega_k/2` を含めて
   :math:`\omega_k b_k^{\dagger} b_k` です。 **出力には振動子の零点エネルギーを含みません** 。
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

``namelist.def`` に、下の表のキーワードと、それに対応する入力ファイル名を1行ずつ書きます。
電子–格子結合の計算には「基本設定」の3ファイルが必要です。ほかのファイルは目的に応じて追加します。

各入力ファイルの先頭の5行はヘッダです。2行目に ``ラベル 個数`` を書きます（ラベルは任意の文字列です）。
番号はすべて0から始まります。数値の行は決まった数の列だけを持ち、余分な列や行、数値でない値があると
入力エラーになります。最適化のフラグは、1が最適化、0が固定です。

.. list-table:: 基本設定（必須）
   :widths: 24 17 24 35
   :header-rows: 1

   * - キーワード
     - 個数
     - データの行
     - 説明
   * - PhononOmega
     - 基準振動の数
     - ``k`` ``omega``
     - 振動数 :math:`\omega_k` （正の値）。
   * - PhononFT
     - 基準振動の数の2乗
     - ``k`` ``r`` ``T``
     - 変換行列 :math:`T_{kr}` 。すべての組を1回ずつ書きます。
   * - PhononCoeff
     - 係数の総数
     - ``k`` ``n`` ``idx`` 、続けて ``idx`` ``フラグ``
     - :math:`c_{kn}` の番号と最適化のフラグ。番号は :math:`k` の小さい順に、 :math:`n=0` から続けて振ります。

.. list-table:: ハミルトニアンの追加項（任意）
   :widths: 24 17 24 35
   :header-rows: 1

   * - キーワード
     - 個数
     - データの行
     - 説明
   * - EPCoupling
     - 行の数
     - ``r`` ``i`` ``g``
     - 電子密度と変位の結合 :math:`g_{ri}` 。書かない組は0です。同じ組は1回だけ書けます。
   * - OffDiagEPCoupling
     - 行の数
     - ``i`` ``j`` ``spin`` ``r`` ``h``
     - 変位によるホッピングの変調。各行が両方向を含みます。
   * - PhononShift
     - 基準振動の数
     - ``r`` ``s``
     - 線形項 :math:`-s_r x_r` の係数 :math:`s_r` 。省略すると0です。
   * - PhononAnharmonic
     - 行の数
     - ``r`` ``delta_a`` ``b``
     - 変位 :math:`x_r` の二次・四次の補正。変位ごとに1行です。

.. list-table:: 波動関数の相関因子（任意）
   :widths: 24 17 24 35
   :header-rows: 1

   * - キーワード
     - 個数
     - データの行
     - 説明
   * - ElePhProj
     - :math:`\alpha` の個数
     - ``i`` ``r`` ``idx`` 、続けて ``idx`` ``フラグ``
     - :math:`\alpha_{ir}` の番号と最適化のフラグ。すべての組を1回ずつ書きます。複数の組に同じ番号を付けられます。キーワードが無ければ :math:`\alpha` は使いません。
   * - ElePhProjAux
     - :math:`\beta` の個数
     - ``r`` ``idx`` 、続けて ``idx`` ``フラグ``
     - :math:`\beta_r` の番号と最適化のフラグ。キーワードが無ければ :math:`\beta` は使いません。

.. list-table:: 変分パラメータの初期値（任意）
   :widths: 24 17 24 35
   :header-rows: 1

   * - キーワード
     - 個数
     - データの行
     - 説明
   * - InPhononCoeff
     - PhononCoeff と同じ
     - ``idx`` ``実部`` ``虚部``
     - :math:`c_{kn}` の初期値（下の「初期値と再開」）。
   * - InElePhProj
     - :math:`\alpha` と :math:`\beta` の個数の和
     - ``idx`` ``実部`` ``虚部``
     - :math:`\alpha` 、続けて :math:`\beta` の初期値。

.. list-table:: 物理量の測定（任意）
   :widths: 24 17 24 35
   :header-rows: 1

   * - キーワード
     - 個数
     - データの行
     - 説明
   * - XiNj
     - 組の数
     - ``出力番号`` ``r`` ``i``
     - 変位とサイトの電子数の相関 :math:`\langle x_r n_i \rangle` 。
   * - XiXj
     - 組の数
     - ``出力番号`` ``r`` ``r'``
     - 変位どうしの相関 :math:`\langle x_r x_{r'} \rangle` 。
   * - PhononHistogram
     - 行の数
     - ``r`` ``Nbin`` ``Xmin`` ``Xmax``
     - 変位 :math:`x_r` の確率分布。測定する変位ごとに1行です。

``NVMCCalMode = 1`` では、測定用のファイルを省略しても各変位の平均 :math:`\langle x_r\rangle` を出力します。
``XiNj`` と ``XiXj`` で :math:`m` 組を指定する場合は、ファイルごとに出力番号を0から :math:`m-1` まで
1回ずつ使います。結果はそれぞれ ``xxx_xinj_yyy.dat`` と ``xxx_xixj_yyy.dat`` に出力番号の順に並びます。

**XiNj の入力例**

変位0とサイト1の電子数の相関 :math:`\langle x_0 n_1\rangle` を測ってみます。
``namelist.def`` に ``XiNj xinj.def`` と書き、測定する組を入力ファイル ``xinj.def`` に指定します。

.. code-block:: text

    ======================
    NXiNj 1
    ======================
    ======================
    ======================
    0 0 1

``0 0 1`` は順に出力番号0、変位番号0、サイト番号1を表します。
``xxx_xinj_yyy.dat`` の第1列は変位番号0、第2列はサイト番号1、第3列は :math:`\langle x_0 n_1\rangle` です。

**2サイトの入力例**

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

**ホッピングの変調（SSH 型）**

``namelist.def`` に ``OffDiagEPCoupling bond.def`` を加えると、次の項を計算します。
各行の係数 :math:`h` の単位はエネルギーを変位の単位で割ったものです。

.. math::

   H_{\rm SSH}=\sum_{i<j,\sigma,r} h_{ij\sigma r} x_r B_{ij\sigma},
   \qquad B_{ij\sigma}=c^\dagger_{i\sigma}c_{j\sigma}
                        +c^\dagger_{j\sigma}c_{i\sigma}.

次の ``bond.def`` は、両スピンでボンド (0, 1) に :math:`0.2(x_1-x_0)` を掛けます。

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

-  サイトと変位の番号は0始まりです。 :math:`i<j` とし、上スピンは0、下スピンは1です。
   実数の係数を使い、スピンを保存します。行数は1以上です。
   同じ ``i j spin r`` は1回だけ書きます。異なる変位からの寄与は加算します。
-  ``Trans`` の項は :math:`-tB` なので、同じボンドとスピンの実効値は
   :math:`t_{\rm eff}=t-\sum_r h_r x_r` です。対応する ``Trans`` がなくても使えます。
   旧形式で両向きを同じ係数で書いていた場合、係数はそのままで :math:`i<j` の行だけを残します。
   片方向だけの場合や両方向で係数が異なる場合は、移行前に模型を確認してください。
-  **配布例の局所エネルギー**　 ``samples/ElectronPhonon/SSH`` では :math:`t=1` で、
   2電子が結合性軌道を占めます。各スピンで :math:`B_{01\sigma}` の固有値は1なので、
   ホッピングの定数項は :math:`-2` です。 ``phononft.def`` の変換を使うと、
   両スピンの変調項の和は :math:`0.4(x_1-x_0)=-0.2q_0+0.8q_1` です。

   振動数 :math:`\omega_k` の振動子に線形項 :math:`f_k q_k` を加えると、平方完成により
   中心は :math:`-f_k/\omega_k` に移り、エネルギーは :math:`f_k^2/(2\omega_k)` だけ下がります。
   この例の振動数は1と2で、 ``initial.def`` は移動後の中心 :math:`(0.2,-0.4)` を持つ
   ガウス型の基底状態を与えます。したがって、零点エネルギーを除いた局所エネルギーはどの標本でも同じです。

   .. math::

      E_{\rm loc}=-2-\frac{(-0.2)^2}{2\cdot 1}-\frac{0.8^2}{2\cdot 2}
                 =-2-0.02-0.16=-2.18 .

-  **試行関数の制約**　例えば1モードでサイト交換が変位を変えず、全電子配置の振幅が非ゼロの場合、
   交換対称な2サイトの密度相関因子は両サイトで同じ係数になります。粒子数が固定なら電子と振動子は積状態となり、
   :math:`B=\sum_\sigma B_{01\sigma}` に対して
   :math:`\langle xB\rangle-\langle x\rangle\langle B\rangle=0` です。
   サイトごとに密度との相関が異なる場合はこの量が非ゼロになり得ます。
   対称性と、表現したい相関が両立するかを確認してください。

**変位とボンドの相関の測り方**

:math:`\langle x_r B_{ij\sigma}\rangle` は直接出力されません。波動関数を固定すると、
結合係数 :math:`h` を変えても標本の生成は変わりません。次の手順で相関を求められます。

1. 同じパラメータファイルを使い、別々のディレクトリで2回測定します（ ``NVMCCalMode = 1`` ）。
   ``RndSeed`` は同じ非負の整数にし、標本数、更新条件、MPI ランク数、 ``NSplitSize`` 、
   スレッド数をそろえます。再最適化はしません。
2. 2回目は ``bond.def`` の対象の1行だけ、係数を :math:`h_1` から :math:`h_2` に変えます。
   上の例のデータの先頭行を ``0 1 0 0 0.8`` にすると、 :math:`h_2-h_1=1` です。
3. 同じブロック番号の ``xxx_out_yyy.dat`` の第1列を :math:`E_1,E_2` として、
   ブロックごとに次の値を求めます。

   .. math::

      \langle x_r B_{ij\sigma}\rangle
      = \frac{E_2-E_1}{h_2-h_1} \qquad (h_2\ne h_1).

上の変更ではエネルギー差がそのまま :math:`\langle x_0 B_{01\uparrow}\rangle` です。
配布例の結合性軌道では :math:`B_{01\uparrow}` の固有値が1なので、
同じブロックの :math:`\langle x_0\rangle` と一致します。
両スピンの和を求めるには、同じ ``i j r`` の両スピンの係数を同じ量だけ変えます。
統計誤差は、独立な乱数種ごとに求めた相関のばらつきから見積もってください。
共分散を求めるときは、 ``xxx_phonon_x_yyy.dat`` の平均変位と
``OneBodyG`` で指定した両方向の1体グリーン関数の和を掛け、上の相関から引きます。

**変位の非調和ポテンシャル**

``namelist.def`` に ``PhononAnharmonic anh.def`` を加えます。
例えば、次の ``anh.def`` は変位0に :math:`-1.5x_0^2+0.25x_0^4` を加えます。

.. code-block:: text

    ======================
    NPhononAnharmonic 1
    ======================
    ======================
    ======================
    0 -1.5 0.25

-  行の数は1以上、基準振動の数以下です。変位番号は0から始め、同じ番号は1回だけ指定します。
   書かなかった変位の補正は0です。変位が長さの単位なら、係数の単位は順にエネルギーを長さの2乗、4乗で割ったものです。
-  補正がそれぞれ下に有界になるよう :math:`b_r\geq 0` とし、
   :math:`\delta a_r<0` なら :math:`b_r>0` を指定します。
   基準項と合わせると安定な場合でも、負の二次補正だけを指定することはできません。
-  1振動子で :math:`x=q/\sqrt{M\omega}` のとき、全ポテンシャルを
   :math:`ax^2+bx^4` にするには :math:`\delta a=a-M\omega^2/2` とします。
   正の基準振動数を保ちます。上の例で :math:`M=\omega=1` とすると、
   全ポテンシャルは :math:`-x^2+x^4/4` となり、極小は :math:`x=\pm\sqrt{2}` です。
-  エネルギーとその二乗、最適化のエネルギー相関に補正が入ります。変分パラメータは増えません。
   最適化で保存するパラメータに補正は含まれないため、測定でも同じ定義ファイルを指定してください。
   分布を出力するには別途 ``PhononHistogram`` を指定します。

``samples/ElectronPhonon/DoubleWell`` に測定と最適化の入力例があります。
極小を :math:`q` に換算し、最高次数 :math:`N` の基底が届く範囲の目安 :math:`\sqrt{2N+1}` と比べてください。
次数と基準振動数を変え、物理的なポテンシャルを保つように変換行列と二次補正を調整して、
零点を戻したエネルギーと変位分布の収束を確認してください。
高次の係数を同時に最適化すると、低次で使えた更新幅でもエネルギーが振動したり、
更新対象がなくなったりすることがあります。変化が大きくなった場合は、
初期状態に戻して ``DSROptStepDt`` を小さくし、エネルギーと
``xxx_SRinfo.dat`` の第2列を確認してください。

高次の展開では、まれに現れる大きな変位がエネルギーの分散の大半を占めることがあります。
短い測定では誤差を小さく見積もったり、基底エネルギーを下回る値が出たりします。
最適化の履歴から最低値を選ばず、保存したパラメータを固定して長く測定し、
乱数種と標本数を変えて平均と誤差が安定するかを確認してください。

**変位の分布**

変位の分布を測定する場合は、 ``namelist.def`` に次の行を加えます。

.. code-block:: text

    PhononHistogram hist.def

例えば、次の ``hist.def`` では変位0の測定範囲を8等分します。

.. code-block:: text

    ======================
    NPhononHistogram 1
    ======================
    ======================
    ======================
    0 8 -2.0 2.0

1行以上を指定します。変位番号は0から始め、重複させないでください。
各行の ``Nbin`` は正の整数で、有限の両端を ``Xmin < Xmax`` の順に指定します。
全行の ``Nbin + 2`` の合計は 1,048,576 以下です。
倍精度で境界が狭義単調増加し、両端の差、各区間の幅とその逆数が有限である必要があります。
最適化と測定の両方で入力を検査し、 ``NVMCCalMode = 1`` のときだけ集計・出力します。

ModPara ファイルには次のパラメータを書けます。

-  ``DPhononSigma``

   **形式 :** double型 (デフォルト値: 1.5)

   **説明 :** 振動子の座標を更新するときの提案の幅です。座標 :math:`q_k` の新しい値は、そのときの電子配置での
   波動関数の Gaussian 部分の中心（ :math:`\alpha` と :math:`\beta` で決まる値）のまわりに、この幅の正規分布から選びます。
   この幅を :math:`\sigma` とすると、中心からのずれは :math:`\sigma Z` です。
   標準正規乱数 :math:`Z` は Box–Muller 法で作ります。32ビットの一様乱数 :math:`u` は
   0から :math:`1-2^{-32}` までの値を取るので、対数に入る :math:`U=1-u` の最小値は
   :math:`2^{-32}` です。このため、中心からの距離は最大で幅の約6.66倍です。

   .. math::

      |Z|\leq\sqrt{-2\ln U}\leq\sqrt{-2\ln(2^{-32})}=\sqrt{64\ln 2}\simeq 6.66 .

   全基準振動での Hermite 多項式の最高次数を :math:`N` とします。分布の裾も調べられるように、
   調和振動子の古典的な転回点 :math:`\sqrt{2N+1}` よりもさらに3だけ遠くまで提案が届くことを条件としています。

   .. math::

      \sigma \geq \frac{\sqrt{2N+1}+3}{\sqrt{64\ln 2}} .

   例えば :math:`N=1` では0.711、 :math:`N=24` では1.502、 :math:`N=40` では1.81を指定できます。
   デフォルト値は23次までこの条件を満たします。幅が足りない場合は、入力時に表示される下限以上の値を指定してください。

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
     - 全エネルギーの平均、二次モーメント、相対分散など。振動子と結合の寄与を含み、零点エネルギーを除きます。
   * - xxx_phonon_x_yyy.dat
     - ``r`` :math:`\langle x_r \rangle` 。物理量の計算で、すべての変位について出力します。
   * - xxx_xinj_yyy.dat
     - ``r`` ``i`` :math:`\langle x_r n_i \rangle` 。 ``XiNj`` で指定した組。
   * - xxx_xixj_yyy.dat
     - ``r`` ``r'`` :math:`\langle x_r x_{r'} \rangle` 。 ``XiXj`` で指定した組。
   * - xxx_phonon_hist_yyy.dat
     - ``PhononHistogram`` の各区間の ``r j lo hi p density`` 。
   * - xxx_phonon_hist_tail_yyy.dat
     - 指定した変位ごとの ``r p_left p_right W`` 。
   * - \*\*\*_phonon_coeff_opt.dat
     - 最適化した :math:`c_{kn}` 。 ``NSROptItrSmp`` が2以上のときに出力します。
   * - \*\*\*_eleph_proj_opt.dat
     - 最適化した :math:`\alpha` 、続けて :math:`\beta` 。 ``NSROptItrSmp`` が2以上のときに出力します。
   * - xxx_time_zzz.dat
     - 従来の行の次に、振動子の座標の更新の受理率と提案の回数を出力します。

``xxx_out_yyy.dat`` の第1・2列は平均エネルギー :math:`E` の実部と虚部、第3列は
:math:`M_2=\langle |E_{\rm loc}|^2\rangle` です。この実数計算での分散は :math:`M_2-E^2` です。
第4列は相対分散 :math:`(M_2-E^2)/E^2` で、 :math:`E=0` では定義できません。
第5・6列は :math:`S_z` と :math:`S_z^2` の平均です。エネルギーの統計誤差は、独立なビンの平均値から別に見積もってください。

``OneBodyG`` と ``TwoBodyG`` のグリーン関数には電子と変位の相関因子が入ります。
``TwoBodyGEx`` は各標本で一体グリーン関数の積を取ってから平均します。
``***_opt.dat`` と ``xxx_var_zzz.dat`` には、振動子のパラメータも並びます。

**変位の確率分布**

``PhononHistogram`` を指定すると測定ブロックごとにテキスト2ファイルを出力します。
``-b`` を指定した場合も同じです。出力先、接頭辞、開始番号には
``OutputDir`` 、 ``CDataFileHead`` 、 ``NDataIdxStart`` を使います。
入力の行順に、区間番号 ``j`` が0から昇順に並びます。空の区間も出力します。
測定する変位は :math:`x_r=\sum_k T_{kr}q_k` です。
``lo <= x_r < hi`` に入った標本の重みの和を、ブロック全体の重みの和 ``W`` で割った値が
確率 ``p`` です。確率密度 ``p / (hi - lo)`` は変位の逆数の単位を持ちます。
左の裾は ``x_r < Xmin`` 、右の裾は ``x_r >= Xmax`` です。
計算環境によって内側の区間境界の丸めが変わることがあります。
後処理には出力の ``lo`` と ``hi`` を使ってください。これらは標本の分類に使った境界値です。

.. math::

   p_{\rm left}+\sum_j P_j(\mathrm{hi}_j-\mathrm{lo}_j)+p_{\rm right}=1,
   \qquad P_j=\frac{p_j}{\mathrm{hi}_j-\mathrm{lo}_j}.

同じ区間を使った複数のブロックをまとめるときは、各ブロックの確率を
``W`` で加重平均します。 ``samples/ElectronPhonon/Displacement`` に
2つのガウス分布を測定する例があります。

使える範囲
----------

次の条件で使えます。条件から外れる設定は、入力を読んだ段階でエラーになります。

-  変分パラメータが実数で、粒子数が決まっていて、 :math:`S_z` を保存する計算（ ``Orbital`` または
   ``OrbitalAntiParallel`` ）。局在スピンは扱えません。
   軌道の初期値は ``InOrbital`` などによる上書き後に有限の実数である必要があります。
   ``TransSym`` で使用する射影重みの虚部は0にしてください。負の実数も使えます。

-  ``OneBodyG`` 、 ``TwoBodyG`` 、 ``TwoBodyGEx`` では、生成・消滅演算子の各対でスピンをそろえてください。
   例えば ``i 0 j 0 k 1 l 1`` は使えます。合計のスピンは変わらなくても ``i 0 j 1 k 1 l 0`` は扱えません。

-  電子の更新は ``NExUpdatePath`` が0または1。

-  最適化（ ``NVMCCalMode = 0`` ）と物理量の計算（ ``NVMCCalMode = 1`` ）。SR 法は直接解法（ ``NStore`` 0・1）と
   CG 法（ ``NSRCG`` 1・2）のどちらも使えます。

-  MPI 並列。 ``NSplitSize`` が2以上の計算、複数の入力を同時に計算する ``-m`` オプションにも対応しています。
   射影を分割するとき（ ``NSplitSize > 1`` ）は ``NSRCG = 0`` にしてください。
   CG 法を使うときは ``NSplitSize = 1`` にしてください。

-  ``reweight`` 、パラメータのバイナリ出力（ ``-b`` ）、 ``OutputDir`` 。

使えないものは次のとおりです。

-  複素数の変分パラメータ、 ``OrbitalGeneral`` 、 ``OrbitalParallel`` 、 ``NGrandCanonical`` 、BackFlow、RBM、
   ``Twist`` 、 ``OptTrans`` の最適化、Lanczos 法、 ``InUpdateWeight`` 。

-  ``Exchange`` 、 ``PairHop`` 、 ``InterAll`` 、 ``NBodyInterAll`` 、 ``AnomalousTerm`` 、 ``NBodyG`` 、
   ``AnomalousG`` 、スピンを反転する ``Trans`` 。

-  Pfaffian のブロック更新を有効にしたビルド（CMake の ``PFAFFIAN_BLOCKED=ON`` ）。この機能を使うときは
   ``PFAFFIAN_BLOCKED=OFF`` （デフォルト）でビルドしてください。

-  二体の電子–変位相関因子。

警告
----

計算の途中で次の警告が標準エラー出力に出ることがあります。どちらも計算は続きます。
1種類につき最初の5回だけ行を出し、計算の終わりに、何回中何回あったかを出します。

-  ``sampling N: fewer than 0.001 of the updates were accepted ...``

   1回のサンプリングで、電子の更新、または振動子の座標の更新の受理率が0.001未満だったマルコフ鎖があります。
   その回の平均は信頼できません。電子側は、 :math:`\alpha` が大きくなって電子配置が動けなくなっていることが
   考えられます。振動子側は、 ``DPhononSigma`` が波動関数の幅から大きく外れていることが考えられます。
   電子はホップと交換を合算し、振動子は全モードを合算して判定します。交換だけが進む場合や、
   一部のモードだけが動かない場合には警告が出ないことがあります。 ``xxx_time_zzz.dat`` の受理率に加え、
   初期値や乱数種を変えたときの密度と変位も比較してください。

-  ``SR update N: DSROptRedCut = ... removed A of the B optimized parameters ...``

   SR 法の更新で、最適化するパラメータの半分より多くが ``DSROptRedCut`` によって更新から外れました。
   振動子のパラメータは、重なり行列の対角成分の大きさが電子のパラメータと大きく違うことがあり、
   デフォルト値（0.001）では大半が更新から外れて、最適化が途中で止まることがあります。
   ``xxx_SRinfo.dat`` の第2列は更新対象の数、第4列はしきい値で外れた数です。
   全固定または全除外で更新対象が0のときは、直接法と CG 法のいずれも、その回の更新を省きます。
   この場合は最初の1回だけ、解法ごとに別の警告も出ます。更新がなかったことから収束は判断できません。

計算の進め方
------------

-  **DSROptRedCut**　更新から多くのパラメータが外れる警告が続くときは、 ``DSROptRedCut`` を小さくしてください。
   小さくしすぎると、サンプリングが不十分なときに SR 法の行列が正定値でなくなって計算が止まることがあります
   （ ``StcOpt info=...`` ）。そのときは、しきい値を少し大きくするか、初期値を変えてください。

-  **結合が強いとき**　結合の無い状態から最適化を始めると、エネルギーの高い別の極小に止まることがあります。
   弱い結合で最適化した結果（ ``***_opt.dat`` ）を初期値にして、結合を少しずつ強くしてください。

-  **CG 法の反復の上限**　 ``NSROptCGMaxIter`` が正でないときは、固定と ``DSROptRedCut`` による
   除外の後に残った更新対象の数が反復の上限です。この回数で収束しなければ、上限を大きくしてください。

-  **一様な変位**　 :math:`L` サイトで電子数 :math:`N_e` を固定し、 :math:`T=I` 、
   :math:`g_{ri}=g\delta_{ri}` 、全モードの振動数が :math:`\omega` の場合を考えます。
   以下の換算は :math:`\Delta V=0` で、SSH 型の項が一様な変位で変わらない場合
   （SSH 型の結合がない場合や変位差だけに結合する場合）に使えます。
   各サイトの ``PhononShift`` に :math:`s=gN_e/L` を指定すると、一様な変位を取り除けます。
   対応する状態について、シフトあり（添字 :math:`s` ）からシフトなし（添字0）への換算は

   .. math::

      E_0 = E_s - \frac{g^2 N_e^2}{2\omega L},\qquad
      \langle x_i\rangle_0 = \langle x_i\rangle_s - \frac{s}{\omega} .

   振動数が異なる場合などには、配置によってエネルギー差が変わることがあります。
   また、Hermite 展開を打ち切って別々に最適化した変分エネルギーの差には、近似の影響も含まれます。

-  **静的な変位**　 :math:`\beta_r` は波動関数の変位に線形な項の係数です。格子の静的なひずみを表す際に使えます。
   変位の平均は ``xxx_phonon_x_yyy.dat`` で確認してください。

-  **提案の幅**　受理率だけで判断せず、幅を変えてエネルギーと :math:`\langle x \rangle` 、
   :math:`\langle x^2 \rangle` が変わらないことを確かめてください。

.. _electronphonon_ref:

参考文献
--------

[Ohgoe-Imada 2014] T. Ohgoe and M. Imada, Phys. Rev. B **89**, 195139 (2014).
