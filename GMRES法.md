# [WIP] GMRES法の解説
## 概要
GMRES 法(Generalized Minimal RESidual method)とは、Krylov 部分空間を用いた連立一次方程式の反復解法の一種であり、  
m 次連立一次方程式  
Ax = b  
を k 次 Krylov 部分空間内で残差ベクトル r = Ax - b のノルムを最小化することで x の近似解を求める手法(k = 1, ..., m)。  

## [WIP] 詳細
r_0 = A x_0 - b  
x_k = x_0 + z_k  
r_k = r_0 - A z_k  のノルムを最小化する z_k を見つける  
k 次 Krylov 部分空間は
```math
\mathcal{K}_k(r_0) = \rm{span}\{r_0, A r_0, ..., A^{k-1} r_0\}
```
である。しかし、`$r_0, A r_0, ..., A^{k-1} r_0$`は線形従属に近いため Arnoldi 法や Lancozs 法で正規直交系を計算する。  
Arnoldi 法で `$\mathcal{K}_k$` の正規直交系  
```math
q_1, q_2, ..., q_k
```
を得たとき、これらを並べた `$m \times k$` 行列を `$Q_k$` とすると、`$Q_k$` は `$\mathcal{K}_k(r_0)$` から `$\mathbb{R}^k$` への基底変換行列である。  
また、Arnoldi 法のアルゴリズム中で
```math
Q_{k+1} \tilda{H}_k = A Q_k
```
を満たす `$(k+1) \times k$` 次の上 Hessenberg 行列 `$\tilda{H}_k$` が計算される。  
`$Q_k$` は直交行列であるから、上の式より
```math
\|r_k\| &= \|r_0 - A z_k\| 
&= \|r_0 - A Q_k y\| 
&= \|r_0 - Q_{k+1} \tilda{H}_k y\| 
&= \|\beta e_1 - \tilda{H}_k y\|
```
が成り立つ。  
従って、r_k を最小化するような z_k を見つけることは最後の等式を最小化する y を見つけることに帰着される。  
この問題を最小二乗法で解くことで k ステップ目の近似解 x_k が  
```math
x_k = x_0 + Q_k y 
```
により求まる。