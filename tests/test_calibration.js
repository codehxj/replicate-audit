const fs=require('fs'),vm=require('vm'),assert=require('assert')
const html=fs.readFileSync(process.argv[2],'utf8')
const stub=()=>({textContent:'',children:[],append(e){this.children.push(e)},replaceChildren(){this.children=[]},setAttribute(k,v){this[k]=v}})
const ids={}
for (const m of html.matchAll(/id="([\w-]+)"/g)) ids[m[1]]=stub()
ids.payload.textContent=html.split('id="payload">')[1].split('</script>')[0]
const document={getElementById:id=>ids[id],createElement:stub,createElementNS:stub}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document})
assert.strictEqual(ids.v.textContent,'0.2136')
assert.strictEqual(ids.order.children.length,9)
for (let name of ['raw','mean','optimal']) {
 ids[name].onclick()
 assert.strictEqual(ids.v.textContent,({raw:'1.0000',mean:'0.0000',optimal:'0.2136'})[name])
}
ids.w.oninput({target:{value:'0.25'}})
assert.strictEqual(ids.v.textContent,'0.2500')
assert.strictEqual(ids.stats.children[4].children[1].textContent,'6.3%')
assert.strictEqual(ids.plot.children.filter(e=>e.points).length,2)
console.log('Calibration report data, controls, drawing operations and dynamic metrics verified in Node.')
