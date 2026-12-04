/** @type {import('tailwindcss').Config} */
export default {
  content: ["./index.html", "./src/**/*.{js,jsx}"],
  // Page bodies are styled by legacy.css; Tailwind's reset would change their headings, tables and form controls.
  corePlugins: { preflight: false },
  theme: {
    extend: {
      colors: {
        ink: "#17362c",
        "ink-2": "#24503f",
        paper: "#faf7f1",
        line: "#e4ddd0",
        muted: "#6f6a5f",
      },
    },
  },
  plugins: [],
};
