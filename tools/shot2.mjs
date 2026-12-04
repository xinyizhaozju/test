import { chromium } from 'playwright';
const b=await chromium.launch(); const p=await b.newPage({viewport:{width:1440,height:1000}});
await p.goto('http://127.0.0.1:8080/#/gene/CCL17'); await p.waitForSelector('.expr-chart');
await p.click('.mode[data-m=bin]'); await p.waitForTimeout(500);
await p.locator('#expr-charts').screenshot({path:'/tmp/c_expr.png'});
await p.locator('#diff-lsn').screenshot({path:'/tmp/c_diff.png'});
await b.close();
