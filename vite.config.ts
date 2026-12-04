import { defineConfig } from 'vite';
import react from '@vitejs/plugin-react';
import tailwindcss from '@tailwindcss/vite';

// Static SPA build: all asset URLs are relative (base: './'),
// so dist/ can be opened from any folder or served from any path.
export default defineConfig({
  base: './',
  plugins: [react(), tailwindcss()],

  server: {
  host: '127.0.0.1',
  port: 5173,
  strictPort: true,
  },
  
  build: {
    chunkSizeWarningLimit: 1600,
  },
});
