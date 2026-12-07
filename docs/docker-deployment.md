# Docker Compose 部署與搬移

本部署包含 React 靜態前端（Nginx）、Python/FastAPI 分析服務，以及現行
DuckDB / Parquet 資料。DuckDB 是檔案型資料庫，不需要額外啟動 PostgreSQL/MySQL。
所有 API 透過前端同一個網址存取，不需要修改遠端電腦的 IP 或重新編譯前端。

## 20261207：固定前綴 /BreastCancerAtlas/

新版前後端 images 為 breast-cancer-atlas-backend:20261207 與 breast-cancer-atlas-web:20261207，
支援最多 200 個輸入。完整部署 archive 含 images、data/artifacts，舊版部署包仍保留。
公開頁面、assets、favicon、API、docs 與 OpenAPI 都位於 /BreastCancerAtlas/ 下。
根路徑會轉至此前綴；未加前綴的 /api、/docs、/health 不對外提供。
專案根 Compose 與 deploy/compose.env.example 預設標籤已更新；如既有 .env
仍指定舊 BCDB_IMAGE_TAG，請改成 20261207。Docker 前綴固定，修改主機 port 不需要重建 image。
本機 Vite 開發模式仍預設 /，不影響既有 VM 開發服務。

## 在另一台電腦開啟完整部署包

含 20261207 images 與執行期資料的完整檔名為
`breast-cancer-atlas-docker-20261207-amd64.zip`，快速步驟見 `deploy/QUICKSTART.md`。

先安裝 Docker Engine + Docker Compose v2，或 Docker Desktop（Linux containers）。
建議先配置 4 CPU、16 GB RAM 與至少 25 GB 可用空間；這是起始配置建議，
多使用者或大量多基因分析可能需要更多記憶體。不要增加 Uvicorn workers 而未評估記憶體，
每個 worker 都會重新載入 cohort matrices。

```bash
unzip breast-cancer-atlas-docker-20261207-amd64.zip
cd breast-cancer-atlas
sha256sum -c SHA256SUMS
docker load -i docker-images.tar
docker compose up -d --no-build --pull never --wait --wait-timeout 600
```

瀏覽器開啟 **http://localhost:8080/BreastCancerAtlas/**。首次啟動需要載入資料，請等服務 healthy。
Windows 可在 WSL2 內執行上述指令；macOS 可用 `shasum -a 256 -c SHA256SUMS`。
若部署包沒有 `docker-images.tar`，以 `docker compose up -d --build --wait --wait-timeout 600`
取代 load/no-build 步驟，建置時需要網路。含 images 的部署包可在相同 CPU 架構離線啟動；
Docker 必須預先安裝。API 文件的 Swagger UI 仍可能需要外部 CDN，網站分析本身不需要。

預先建置 images 的 CPU 架構以 `docker image inspect breast-cancer-atlas-backend:20261207
--format '{{.Architecture}}'` 為準。本機驗證目標為 Linux x86_64 / amd64。
Apple Silicon / ARM64 請使用有網路的原生 `docker compose build`，不要假設 amd64 image
可直接原生執行；ARM64 build 尚未在本專案驗證。

## 區域網路開放與連接埠

可使用 5050：在 `.env` 設 `BCDB_HTTP_PORT=5050`，再執行 `docker compose up -d`。
網址變為 `http://localhost:5050/BreastCancerAtlas/`，不需重建 image。
網管反向代理的 upstream 也改為 `http://127.0.0.1:5050`（不要加尾端斜線），
範例見 `deploy/nginx-host-example.conf`。前綴只由容器在轉交後端時移除一次；
請勿同時在外層 rewrite 去除前綴。HTTPS 終止與外部 Host/Proto headers 由網管管理。

預設只綁定 localhost，以免無登入驗證的研究服務直接暴露於網路。
需要給同網路其他人使用時：

```bash
cp deploy/compose.env.example .env
```

在 `.env` 設定 `BCDB_BIND_ADDRESS=0.0.0.0`，可將 `BCDB_HTTP_PORT=8080` 改成其他 port。
再執行 `docker compose up -d`，從其他電腦開啟 `http://部署電腦IP:8080/BreastCancerAtlas/`。
後端 8000 不對主機公開。對外上線前請另設 TLS、身分驗證與防火牆；此版沒有登入功能。
本次保留原專案套件版本。2026-11-09 建置時 npm audit 回報既有依賴含 17 項 advisories
（含 2 critical）；此工作未進行套件安全升級。Node/build tools 不放入 Nginx runtime
image，但不能據此認定瀏覽器端依賴皆不受影響。公開部署前需另做依賴稽核。

## 直接從原專案目錄建置

原專案有些資料檔僅擁有者可讀。Linux 上請以自己的 UID/GID 建置非 root 後端：

```bash
BCDB_UID=$(id -u) BCDB_GID=$(id -g) docker compose build
docker compose up -d --no-build --wait --wait-timeout 600
```

如果使用 `.env`，將 `BCDB_UID`、`BCDB_GID` 設為 `id -u`、`id -g` 的結果。
部署包會將檔案模式正規化為可讀取，因此搬移後不依賴原主機的 UID。
UID/GID 只在建置 image 時生效；更改 image user 後，既有 cache volume 的擁有者也必須相容。

## 資料與快取

- `data/`：執行期必要的 CSV、CytoSig 與來源 manifests；唯讀掛載。
- `artifacts/`：現行 `relationships.duckdb`、必要 Parquet 與來源 manifests；唯讀掛載。
- `semantic/`：收錄在後端 image 的 schema 與說明。
- `analysis-cache`：Compose named volume，保存可重算的 SQLite survival cache。
- 不攜帶舊的預算結果快取，以免跨 snapshot 使用舊結果；首次分析會重新計算。
- 不包含原始下載全集、歷史 DB、logs、PID、`.env`、`.venv`、`node_modules` 或開發者設定。

這是完整「網站執行期」部署包，不是原始資料重處理／重建全集。請另外保存研究原始資料。
資料中的原始來源路徑可能仍保留 provenance 字串，但容器不依賴原機器絕對路徑。
搬移與提供資料給他人之前，請確認上游資源授權與資料使用權限；不要公開上傳含資料的 image/package。

可用 `.env` 的 `BCDB_DEPLOY_DATA_DIR` 與 `BCDB_DEPLOY_ARTIFACTS_DIR` 指定外部資料路徑。
啟動前會檢查必要檔案、DB tables 與 ChIP-Atlas manifest 一致性；缺資料會直接報錯。
更新資料時先 `docker compose down`，置換同一版本的完整資料後再啟動，勿在運作中改寫 DuckDB。

## 維運及驗證

```bash
docker compose ps
docker compose logs --tail=100 backend web
python3 scripts/smoke_deployment.py --url http://127.0.0.1:8080/BreastCancerAtlas
python3 scripts/smoke_prefix_deployment.py --origin http://127.0.0.1:8080
docker compose restart
docker compose down
```

`down` 保留資料與 named volume。只有確定可刪除運算快取時才使用 `docker compose down -v`；
原始資料 bind mounts 不會因此刪除。`unhealthy` 不代表 Compose 自動重啟服務：restart policy
處理的是 process exit；持續 unhealthy 請檢查 logs、RAM 與硬碟。

## 重新產生可搬移部署包

請先完成所有資料匯入／checkpoint，不要在資料重建中打包。現有唯讀網站可以繼續運作。
打包程式會拒絕含 WAL 的 relationship DB，並檢查檔案在打包過程中是否改變。

```bash
BCDB_UID=$(id -u) BCDB_GID=$(id -g) docker compose build
mkdir -p releases
docker image save -o releases/docker-images-20261207.tar breast-cancer-atlas-backend:20261207 breast-cancer-atlas-web:20261207
python3 scripts/package_deployment.py --output releases/breast-cancer-atlas-docker-20261207-amd64.zip --images releases/docker-images-20261207.tar --review-dir releases/review-20261207
```

若目標機可以連網建置，省略 `--images` 可以縮小部署包。
程式不覆蓋既有輸出；重打包請使用新的檔名。每個 package 內有逐檔 `SHA256SUMS` 與
`DEPLOYMENT-MANIFEST.json`，搬移後先驗證再啟動。若有 `.partial` 則代表打包未完成，不可部署。

設計依據：[Compose readiness](https://docs.docker.com/compose/how-tos/startup-order/)、
[Nginx proxy module](https://nginx.org/en/docs/http/ngx_http_proxy_module.html#proxy_pass)。
