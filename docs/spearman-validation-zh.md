# 20261207 網站更新與 Spearman 驗證

本次驗證使用 ESR1、PGR、FOXA1、gene expression、All subtype，TP53 與 stage 均不篩選。每組檢定先選出兩側皆為有限數值的樣本，再各自在這些樣本內取平均秩處理同值。變異為零或配對數不足時，熱圖顯示 NA，pairwise JSON 的 rho 與距離為 null，仍保留配對數 n。可估計且恰為零的相關係數保留為 0。分群建樹時使用的替代距離只影響分群。

## 本次結果

| 查詢 | 比對基準與結果 |
| --- | --- |
| METABRIC | 1,904 位病人，排除三個 query 自身後，20,382 個候選基因 × 3，共 61,146 組。逐組比對有效配對數與 SciPy Spearman ρ，最大絕對差 2.23 × 10⁻¹⁶ 以下。 |
| PRISM | 30 個細胞株、1,546 個藥物欄位，三個 query 共 4,638 個候選檢定，其中 4,635 組有效。於各 query 的 1,545 個有效 p 值內分別做 BH 校正。ρ、p、FDR 的最大絕對差均低於 2.0 × 10⁻¹⁵。 |

METABRIC 有 1,234 個 shared features；與舊版相較，成員與畫面前 12 名順序一致。完整名單有三對近似同分項目互換排序：第 960–961、1110–1111、1191–1192 名。PRISM 符合至少兩個 query 之 ρ ≤ −0.30 的藥物由 80 增至 83 個（新增 7 個、移出 4 個）；新版前三名為 practolol、paricalcitol、dacarbazine。這些排名描述細胞株表現量與藥物 AUC 的關聯，不能解讀為病人用藥建議。

## 啟動新版網站

在另一個空目錄解開完整 ZIP64 檔。須先備妥支援 Linux amd64 映像的 Docker 及 Compose v2。以下指令在解壓後的目錄執行：

```bash
cd breast-cancer-atlas
sha256sum -c SHA256SUMS
docker load -i docker-images.tar
BCDB_IMAGE_TAG=20261207 docker compose up -d --no-build --pull never --wait --wait-timeout 600
```

開啟 http://localhost:8080/BreastCancerAtlas/ 。可在 Search by multiple targets 選 METABRIC 並輸入上述三基因，對照 Similar Measured Features 與 shared drug sensitivity。已有部署時，先記錄既有 port、環境設定與快取 volume，將 image tag 更新為 20261207 後再切換。更多設定見 [部署快速指南](../deploy/QUICKSTART.md)。

## 檢視證據與重跑

ZIP 的 `review/` 包含完整 Git patch、測試執行紀錄、`validation.json`（版本、輸入 SHA-256、誤差與排名），以及以下四個 CSV。摘要也可在 [GitHub 原始碼的驗證報告](spearman-validation-20261207.json) 查看。

- `metabric-pairs.csv`、`prism-valid.csv` 可逐組核對平台與獨立 SciPy 數值。
- `metabric-shared.csv`、`prism-shared.csv` 包含完整修正後排名。

用部署包內的程式與相同資料重新執行（Python 3.12，已依 requirements.txt 安裝相依套件）：

```bash
python -m unittest discover -s tests -p 'test_pairwise_spearman.py' -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m scripts.verify_pairwise_spearman --output-dir verification-rerun
```

驗證程式使用每組有效樣本與獨立的 scipy.stats.spearmanr。固定數值容許絕對誤差為 10⁻¹⁰；另核對配對數、有效檢定集合、METABRIC 顯示的前 12 名及完整 PRISM shared 排名。

部署驗收：從獨立 Compose 網站送出實際 HTTP 查詢，預設顯示的 METABRIC 前 12 名及 PRISM 前 20 名均與參考結果一致。45 項原始碼測試、5 項打包測試與 9 組前端測試通過。另一次後端整套測試發現 115 項中有 2 項未通過，完整紀錄在 `review/backend-tests.txt`。這兩項分別比對舊的 interaction-neighbor API 說明文字、舊的前端互作用圖提示文字；在修正前的 commit 上單獨執行亦得到相同失敗。本版未調整這兩項斷言。

## 套用 Git patch

已下載新版部署包或新版 GitHub 原始碼即可直接使用修正。若要從舊版審查差異，在乾淨的 GitHub clone 以以下指令建立審查分支；將 patch 路徑換成解壓後檔案的位置：

```bash
git switch -c review-spearman 1a485fe4adcf082ed6cad7c36639c8bbc0836eb5
git apply --check /path/to/breast-cancer-atlas/review/source.patch
git am /path/to/breast-cancer-atlas/review/source.patch
```
