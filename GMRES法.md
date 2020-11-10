# GMRES法
## 概要
GMRES 法(Generalized Minimal RESidual method)とは、Krylov 部分空間を用いた連立一次方程式の反復解法の一種であり，  
m 次連立一次方程式  

<div align="center">
<img src="https://render.githubusercontent.com/render/math?math=%5Clarge+%5Cdisplaystyle+%5Cbegin%7Balign%2A%7D%0AA+x+%3D+b%0A%5Cend%7Balign%2A%7D%0A"
alt="\begin{align*}
A x = b
\end{align*}" />
</div>  

を k 次 Krylov 部分空間内で残差ベクトル r = b - Ax のノルムを最小化することで x の近似解を求める手法 (k = 1, ..., m)．  

## イテレーションの詳細
解の初期推定値を x<sub>0</sub> とし，初期残差を r<sub>0</sub> = b - A x<sub>0</sub> とおく．  

**k 回目のイテレーションについて考える．**  
すなわち k-1 回目のイテレーションにおける解の推定値 x<sub>k-1</sub> が与えられている状況で，k 回目のイテレーションにおける推定値 x<sub>k</sub> を求める．  
z<sub>k</sub> を式 x<sub>k</sub> = x<sub>k-1</sub> + z<sub>k</sub> によって定めると，k ステップ目における残差 r<sub>k</sub> は，  

<div align="center">
<img src="https://render.githubusercontent.com/render/math?math=%5Clarge+%5Cdisplaystyle+%5Cbegin%7Balign%2A%7D%0A%5C%7C+r_k+%5C%7C+%26%3D+%5C%7C+b+-+A+x_k+%5C%7C++%5C%5C%0A%26%3D+%5C%7C+b+-+A++%28x_%7Bk-1%7D+%2B+z_k%29+%5C%7C++%5C%5C%0A%26%3D+%5C%7C+r_0+-+A+z_k+%5C%7C++%0A%5Cend%7Balign%2A%7D%0A"
alt="\begin{align*}
\| r_k \| &= \| b - A x_k \|  \\
&= \| b - A  (x_{k-1} + z_k) \|  \\
&= \| r_0 - A z_k \|  
\end{align*}" />
</div>  

となるから，r<sub>k</sub> を最小化することは r<sub>k</sub> - A z<sub>k</sub> のノルムを最小化することに帰着される．  
k 次 Krylov 部分空間は，

<div align="center">
<img src="https://render.githubusercontent.com/render/math?math=%5Clarge+%5Cdisplaystyle+%5Cbegin%7Balign%2A%7D%0AK_k%28r_0%29+%3D+%5Crm%7Bspan%7D%5C%7Br_0%2C+A+r_0%2C+...%2C+A%5E%7Bk-1%7D+r_0%5C%7D%0A%5Cend%7Balign%2A%7D%0A"
alt="\begin{align*}
K_k(r_0) = \rm{span}\{r_0, A r_0, ..., A^{k-1} r_0\}
\end{align*}" />
</div>  

である．しかし，r<sub>0</sub>, A r<sub>0</sub>, ..., A<sup>k-1</sup> r<sub>0</sub> は線形従属に近いため Arnoldi 法や Lancozs 法で正規直交系を計算する．ここでは Arnoldi 法を用いる．  
Arnoldi 法で K<sub>k</sub>(r<sub>0</sub>) の正規直交系  

<div align="center">
<img src="https://render.githubusercontent.com/render/math?math=%5Clarge+%5Cdisplaystyle+%5Cbegin%7Balign%2A%7D%0Aq_1%2C+q_2%2C+%5Cldots%2C+q_k%0A%5Cend%7Balign%2A%7D%0A"
alt="\begin{align*}
q_1, q_2, \ldots, q_k
\end{align*}" />
</div>  

を得たとき，これらを並べた m &times; k 行列を Q<sub>k</sub> とすると，Q<sub>k</sub> は K<sub>k</sub>(r<sub>0</sub>) から ℝ<sup>k</sup> への射影と基底変換を組み合わせた変換行列と思える．特に k = n のとき基底変換行列である．  
(注: 前回までのイテレーションで Q<sub>k-1</sub> が求まっている．従って k 回目では q<sub>k</sub> を新たに求めれば良い．)  
ところで Arnoldi 法のアルゴリズム中では  

<div align="center">
<img src="https://render.githubusercontent.com/render/math?math=%5Clarge+%5Cdisplaystyle+%5Cbegin%7Balign%2A%7D%0AQ_%7Bk%2B1%7D+%5Ctilde%7BH%7D_k+%3D+A+Q_k%0A%5Cend%7Balign%2A%7D%0A"
alt="\begin{align*}
Q_{k+1} \tilde{H}_k = A Q_k
\end{align*}" />
</div>  

を満たす (k+1) &times; k 次の上 Hessenberg 行列 H̃<sub>k</sub> が計算される．
z<sub>k</sub> &in; K<sub>k</sub>(r<sub>0</sub>) を Q<sub>k</sub> によって ℝ<sup>k</sup> へ移したものを y = Q<sub>k</sub> z<sub>k</sub> とすれば，Q<sub>k</sub> が(広義の)直交行列であることに注意して， 

<div align="center">
<img src="https://render.githubusercontent.com/render/math?math=%5Clarge+%5Cdisplaystyle+%5Cbegin%7Balign%2A%7D%0A%5C%7Cr_k%5C%7C+%26%3D+%5C%7Cr_0+-+A+z_k%5C%7C+++%5C%5C%0A%26%3D+%5C%7Cr_0+-+A+Q_k+y%5C%7C+++%5C%5C%0A%26%3D+%5C%7Cr_0+-+Q_%7Bk%2B1%7D+%5Ctilde%7BH%7D_k+y%5C%7C+++%5C%5C%0A%26%3D+%5C%7C%5Cbeta+e_1+-+%5Ctilde%7BH%7D_k+y%5C%7C++%5C%5C%0A%5Cend%7Balign%2A%7D%0A"
alt="\begin{align*}
\|r_k\| &= \|r_0 - A z_k\|  \\
&= \|r_0 - A Q_k y\|  \\
&= \|r_0 - Q_{k+1} \tilde{H}_k y\|  \\
&= \|\beta e_1 - \tilde{H}_k y\|
\end{align*}" />
</div>  

が求まる．ただし，e<sub>1</sub> は ℝ<sup>k+1</sup> の自然な正規直交基底の一番目のベクトル，&beta; = ||r<sub>0</sub>|| である．  
従って，r<sub>k</sub> を最小化するような z<sub>k</sub> を見つけることは ||&beta; e<sub>1</sub> - H̃<sub>k</sub> y|| を最小化する y を見つけることに帰着される．  
これは線形最小二乗問題である．この近似解を ỹ とすると，求める x<sub>k</sub> は，  

<div align="center">
<img src="https://render.githubusercontent.com/render/math?math=%5Clarge+%5Cdisplaystyle+%5Cbegin%7Balign%2A%7D%0Ax_k+%3D+x_%7Bk-1%7D+%2B+Q_k+%5Ctilde%7By%7D+%0A%5Cend%7Balign%2A%7D%0A"
alt="\begin{align*}
x_k = x_{k-1} + Q_k \tilde{y} 
\end{align*}" />
</div>  

となる．  
残差 r<sub>k</sub> が十分に小さければこれを近似解とし，そうでなければ次のイテレーションを行う．

## See Also
- https://www.sciencedirect.com/science/article/pii/S0898122111007905