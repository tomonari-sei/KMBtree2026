# 担当教員の推定

M = 1e6  # モンテカルロ法のサンプルサイズ
         # 計算時間がかかるので、まず M=1e5 で試した方が良い。

set.seed(20261220)  # 再現性のため乱数を固定

source("komaba_campus.R")  # 駒場キャンパス概形（描画用）

# 前処理済みデータの読み込み
data_all = read.csv(file="data_all.csv",
                    colClasses = c("character", rep("numeric", 9)))

# 点集合が、与えられた区域に属すかどうかを返す関数
# （区域の頂点順が反時計回りのときは1、時計回りのときは-1）
belong = function(pX, pY, X, Y){
  # pX, pY: n点のX座標とY座標（測地座標）
  # X, Y: 区域の頂点を表すm点のX座標とY座標（主にm=4）
  n = length(pX)
  m = length(X)

  # 複素数に変換
  pZ = pY + (1i) * pX
  Z = Y + (1i) * X
  Zc = c(Z, Z[1])  # 最初の点を追加（便宜上）
  # 偏角を足していく
  theta = matrix(0, n, m)
  for(i in 1:m){
    theta[, i] = Arg((Zc[i+1] - pZ) / (Zc[i] - pZ))  # in (-pi,pi]
  }
  round(rowSums(theta) / 2 / pi)  # 何周回ったかを返す
}

# 各区域のX座標、Y座標、木の本数、区域数
X_s = as.matrix(data_all[, c(2,4,6,8)])
Y_s = as.matrix(data_all[, c(3,5,7,9)])
tree_s = as.vector(data_all[, 10])
N = nrow(X_s)

# 全区域の描画
plot(KMB[c(1:14,1), 2], KMB[c(1:14,1), 1],type="l", lty=3)
for(i in 1:N){
  polygon(Y_s[i, c(1:4,1)], X_s[i, c(1:4,1)], col=i, density=0)
}

### 初期化
cat("Initializing...\n")

pX_s = runif(M, min(X_s), max(X_s))  # 駒場地区からM個の標本点を抽出する
pY_s = runif(M, min(Y_s), max(Y_s))

b_flag = matrix(FALSE, N, M)  # 標本点が各区域に属すか否か
for(i in 1:N){
  b_flag[i, ] = (belong(pX_s, pY_s, X_s[i,], Y_s[i,]) != 0)
}

area_s = rowSums(b_flag)  # 各区域に属す標本点の個数（面積と同等）
if(min(area_s) == 0){
  stop("too small Monte Carlo sample.")  # 標本点がない区域があったら停止
}

dens_s = tree_s / area_s  # 各区域の密度

### アルゴリズムの概要
# 1) count = 0 とする。
# 2) 密度が最大の区域 i_max を求める。
# 3) 区域 i_max の木の本数を count に加算する。
# 4) 区域 i_max と重なりを持つ区域（自身も含む）は、重複面積に応じて木の本数を減らす。
# 5) その際、本数が負になった場合は本数0とする。
# 6) 区域 i_max に属す標本点は「確定」とする。
# 7) 確定していない標本点について密度を再計算する。
# 8) 上記の 2) - 7) を繰り返す

restree_s = tree_s  # 各区域の残り本数
filled = rep(FALSE, M)  # 確定した標本点を表す配列
count = 0  # 木の合計本数
Li = 0  # ループの回数

while(any(restree_s > 0)){
  i_max = which.max(dens_s)  # 密度最大の区域
  
  add_tree = restree_s[i_max]
  count = count + add_tree  # 合計本数に加算

  selected = b_flag[i_max, ]
  area_selected = sum(selected)
  filled = filled | selected  # 確定した部分を更新

  polygon(Y_s[i_max, c(1:4,1)], X_s[i_max, c(1:4,1)],
          col=i_max, border=NA)  # 確定した部分を色塗り

  for(i in 1:N){
    area_treat = sum(b_flag[i, ] & selected)  # 選ばれた区域との重複面積
    if(area_treat > 0){
      subtr_tree = ceiling(add_tree * (area_treat / area_selected))
      restree_s[i] = max(0, restree_s[i] - subtr_tree)  # 本数を減らす
      b_flag[i, ] = b_flag[i, ] & (!filled)  # 確定していない部分
      area_s[i] = sum(b_flag[i, ])
      if(area_s[i] > 0){
        dens_s[i] = restree_s[i] / area_s[i]  # 密度の再計算
      }else{
        dens_s[i] = 0
      }
    }
  }
  Li = Li + 1
  cat(Li, "-th step done (count =", count, ")\n")
}

cat("\nEstimated number of trees:", count, "\n")

## 参考：M = 1e5 の場合（5回の異なるシード 20261219 ... 20261223 で実験）
# 2034, 2030, 2034, 2024, 2021
# 中央値は 2030

## M = 1e6 の場合（5回の異なるシード 20261219 ... 20261223 で実験）
# 2024, 2023, 2028, 2022, 2022
# 中央値は 2023
