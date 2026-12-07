# 完整離線部署包 — 20261207 / Linux amd64

此完整 archive 包含支援最多 200 個輸入基因的網站、前後端 images、
必要 data/、artifacts/（DuckDB、Parquet、來源 manifests）與 Compose 設定。
不需要另行下載資料或在目標電腦建置 images。需預先安裝 Docker Engine / Desktop
及 Docker Compose v2，使用 Linux containers；預建 images 架構為 amd64 / x86_64。

在新的空目錄中解壓，避免混入舊 .env 或其他版本資料：

```bash
unzip breast-cancer-atlas-docker-20261207-amd64.zip
cd breast-cancer-atlas
sha256sum -c SHA256SUMS
docker load -i docker-images.tar
BCDB_IMAGE_TAG=20261207 docker compose up -d --no-build --pull never --wait --wait-timeout 600
```

瀏覽器開啟 http://localhost:8080/BreastCancerAtlas/ 。macOS 可用 `shasum -a 256 -c SHA256SUMS`。
首次啟動需載入資料；200 基因完整分析可能需要數分鐘。
建議預留 4 CPU、16 GB RAM、至少 25 GB 可用磁碟空間；較多並行查詢需要更多資源。

所有資料使用相對路徑唯讀掛載。archive 已將執行期檔案正規化為可讀取權限；
後端 image 使用 UID/GID 1002:1002，新的 analysis-cache volume 保存可重算快取。
不要把來源資料掛載為可寫入，也不要在服務運作中改寫 relationships.duckdb。
若沿用既有 cache volume，請確認 UID 1002 具有寫入權限。

本版 Spearman 計算、逐組驗證與 Git patch 使用方式見 [中文操作說明](../docs/spearman-validation-zh.md)。

## 驗證與維運

### 改用主機 port 5050

複製 `deploy/compose.env.example` 成同層 `.env`，設定：

```dotenv
BCDB_IMAGE_TAG=20261207
BCDB_HTTP_PORT=5050
BCDB_BIND_ADDRESS=127.0.0.1
BCDB_CORS_ORIGINS=http://localhost:5050
```

再執行 `docker compose up -d --no-build --pull never`，從部署電腦開啟
http://localhost:5050/BreastCancerAtlas/ 。port 是主機映射，容器內 web 仍使用 80，
backend 仍使用 8000；不需要重新 build。只換 port 可保留既有 data/artifacts 與 cache。

### 網管反向代理

網管可把 `deploy/nginx-host-example.conf` 放入既有 Nginx `server {}` 中；
若 Compose 使用 5050，把其中 upstream 改成 `proxy_pass http://127.0.0.1:5050;`。
**port 後不要加斜線，也不要在網管這層移除 /BreastCancerAtlas/。**
例如外部網址可為 https://example.org/BreastCancerAtlas/，API 為
https://example.org/BreastCancerAtlas/api/v1/... 。對外 HTTPS 在網管 Nginx 終止，
由其設定 Host / X-Forwarded-Proto；容器會保留這些資訊，避免轉址回內部 HTTP。
後端信任 Compose 私有網路的 proxy headers，請勿把 backend:8000 公開到主機。

### 檢查指令

```bash
docker compose ps
docker compose logs --tail=100 backend web
python3 scripts/smoke_deployment.py --url http://127.0.0.1:8080/BreastCancerAtlas
python3 scripts/smoke_prefix_deployment.py --origin http://127.0.0.1:8080
docker compose down
```

`down` 保留資料及快取；除非確定要刪除快取，否則不要加 `-v`。
預設只開放本機。若需 LAN 存取，參考 docs/docker-deployment.md 設定
BCDB_BIND_ADDRESS、port、CORS 與防火牆。公開上線前需另外配置 TLS、身分驗證及安全稽核。
沿用的前端依賴在 2026-11-09 build 回報 17 項警示（含 2 critical），本次打包未處理這些警示。

這是完整網站「執行期」資料包，不包含歷史備份、原始資料重建全集、機密設定或舊計算快取。
搬移及分享前請確認上游資料來源授權；本包未上傳至任何公開 registry。
