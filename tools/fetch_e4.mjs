import { chromium } from 'playwright';
const url='https://pmc.ncbi.nlm.nih.gov/articles/instance/9285652/bin/NIHMS1814529-supplement-Renert-Yuval_PMID33453290_SupplTableE4.xlsx';
const b=await chromium.launch(); const ctx=await b.newContext({acceptDownloads:true,userAgent:'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/131.0 Safari/537.36'});
const p=await ctx.newPage();
try{ await p.goto('https://pmc.ncbi.nlm.nih.gov/articles/PMC9285652/',{timeout:60000}); console.log('article title:',await p.title());
 const dl=p.waitForEvent('download',{timeout:60000});
 await p.evaluate(u=>{const a=document.createElement('a');a.href=u;a.download='';document.body.appendChild(a);a.click();},url);
 const d=await dl; await d.saveAs('/workspace/data/raw/Renert-Yuval_PMID33453290_SupplTableE4.xlsx'); console.log('OK');
}catch(e){console.log('ERR',e.message); console.log((await p.content()).slice(0,300));}
await b.close();
