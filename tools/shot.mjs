import { chromium } from 'playwright';
const b=await chromium.launch(); const p=await b.newPage({viewport:{width:1440,height:1000}});
const errs=[]; p.on('pageerror',e=>errs.push(e.message)); p.on('console',m=>{if(m.type()==='error')errs.push(m.text())});
for (const [h,f] of [['#/gene/CCL17','gene'],['#/sets','sets'],['#/kegg','kegg'],['#/samples','samples'],['#/methods','methods']]){
  await p.goto('http://127.0.0.1:8080/'+h); await p.waitForTimeout(1500); await p.screenshot({path:`/tmp/s_${f}.png`,fullPage:true});
}
console.log('errors',errs); await b.close();
