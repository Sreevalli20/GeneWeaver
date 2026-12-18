import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";

export default defineConfig({
  plugins: [react()],
  // Production build is served by the FastAPI backend from
  // geneware/static — keep the two in sync via this outDir.
  build: {
    outDir: "../geneware/static",
    emptyOutDir: true,
    rollupOptions: {
      output: {
        manualChunks(id) {
          if (!id.includes("node_modules")) return;
          if (
            id.includes("recharts") ||
            id.includes("d3-") ||
            id.includes("victory-")
          ) {
            return "charts";
          }
          if (
            id.includes("react") ||
            id.includes("scheduler")
          ) {
            return "vendor";
          }
        },
      },
    },
  },
  server: {
    port: 5173,
    proxy: {
      "/api": {
        target: "http://localhost:8000",
        changeOrigin: true,
      },
    },
  },
});
