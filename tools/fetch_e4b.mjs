import { chromium } from 'playwright';
const b=await chromium.launch(); const ctx=await b.newContext({acceptDownloads:true,userAgent:'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/131.0 Safari/537.36'});
const p=await ctx.newPage();
for (const u of ['https://europepmc.org/article/PMC/PMC9285652','https://www.sciencedirect.com/science/article/pii/S0091674921000075','https://www.jacionline.org/article/S0091-6749(21)00007-5/fulltext']){
 try{ const r=await p.goto(u,{timeout:45000}); await p.waitForTimeout(4000); const html=await p.content();
  console.log(u, r.status(), await p.title(), (html.match(/[^"' ]*mmc\d+\.xlsx|[^"' ]*SupplTableE4[^"' ]*/g)||[]).slice(0,5));
 }catch(e){console.log(u,'ERR',e.message.slice(0,100));}
}
await b.close();
