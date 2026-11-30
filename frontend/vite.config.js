import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'
import process from 'node:process'

// https://vitejs.dev/config/
const base = process.env.VITE_BASE_PATH || '/'
const prefix = base.replace(/\/$/, '')
export default defineConfig({
  base,
  plugins: [react()],
  server: {
    proxy: {
      // 只要網址是 /api 開頭的，Vite 就會自動從內部轉交給 8000 的後端
      [`${prefix}/api`]: {
        target: process.env.VITE_PROXY_TARGET || 'http://127.0.0.1:8000',
        changeOrigin: true,
        rewrite: path => prefix ? path.slice(prefix.length) : path,
      }
    }
  }
})
