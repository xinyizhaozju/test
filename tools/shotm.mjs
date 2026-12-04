import { chromium } from 'playwright';
const b=await chromium.launch(); const ctx=await b.newContext({viewport:{width:390,height:844},deviceScaleFactor:1,isMobile:true,hasTouch:true}); const p=await ctx.newPage();
await p.goto('http://127.0.0.1:8080/#/gene/FLG'); await p.waitForSelector('#gene-head'); await p.waitForTimeout(800);
await p.screenshot({path:'/tmp/m_gene.png',fullPage:true});
await p.goto('http://127.0.0.1:8080/#/kegg'); await p.waitForTimeout(800); await p.screenshot({path:'/tmp/m_kegg.png'});
await b.close();
