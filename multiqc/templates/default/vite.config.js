import { resolve } from "path";

export default {
  root: resolve(import.meta.dirname, "src"),
  build: {
    outDir: "../compiled",
    rollupOptions: {
      input: {
        main: resolve(import.meta.dirname, "src/js/main.js"),
      },
      output: {
        entryFileNames: "js/multiqc.min.js",
        assetFileNames: "css/multiqc.min.css",
      },
    },
    minify: "terser",
    cssMinify: true,
  },
  css: {
    preprocessorOptions: {
      scss: {
        silenceDeprecations: ["import", "color-functions", "global-builtin", "if-function"],
      },
    },
  },
};
