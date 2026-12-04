import { useEffect, useState } from "react";
import { startPlatform } from "./platform.js";

const PAGES = [
  ["gene", "基因查询"],
  ["sets", "关键基因集"],
  ["kegg", "通路富集"],
  ["samples", "样本信息"],
  ["methods", "数据与方法"],
];

const currentPage = () => location.hash.replace(/^#\/?/, "").split("/")[0] || "gene";

export default function App() {
  const [page, setPage] = useState(currentPage);

  useEffect(() => {
    const onHash = () => setPage(currentPage());
    window.addEventListener("hashchange", onHash);
    startPlatform();
    return () => window.removeEventListener("hashchange", onHash);
  }, []);

  return (
    <>
      <header className="sticky top-0 z-20 bg-ink px-3 pt-2.5 text-[#f3efe4] shadow-md sm:px-6 sm:pt-3.5">
        <div className="text-base font-bold tracking-wide sm:text-xl">多中心不同年龄特应性皮炎皮肤精准分子平台</div>
        <div className="mt-0.5 hidden text-xs opacity-75 sm:block">
          Brunner 2018 · Luo 2024 · Renert-Yuval 2021 ｜ 儿童（0–&lt;12 岁）与成年（≥12 岁）AD 皮肤转录组整合
        </div>
        <nav id="nav" className="mt-2.5 flex gap-1 overflow-x-auto [scrollbar-width:none]">
          {PAGES.map(([key, label]) => (
            <a
              key={key}
              href={`#/${key}`}
              data-page={key}
              className={
                "whitespace-nowrap rounded-t-lg px-4 py-2 text-sm no-underline " +
                (page === key ? "active bg-paper font-semibold text-ink" : "text-[#dfe9e2] hover:bg-ink-2")
              }
            >
              {label}
            </a>
          ))}
        </nav>
      </header>
      <main id="app" className="mx-auto max-w-[1440px] px-2.5 pb-8 pt-3 sm:px-6 sm:pb-10 sm:pt-[18px]">
        <div className="loading">正在载入数据…</div>
      </main>
      <div id="tooltip" className="tooltip" hidden />
      <footer className="border-t border-line p-5 text-center text-xs text-muted">
        数据均来自公开数据库与论文补充材料；本平台未使用模拟数据。跨研究合并对照的 Luo 检验为探索性结果，仅供科研参考。
      </footer>
    </>
  );
}
