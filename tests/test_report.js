const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync(process.argv[2],'utf8');
let ids={};
const node=t=>({children:[],textContent:'',append(x){this.children.push(x)},setAttribute(n,v){this[n]=v}});
for (const hit of html.matchAll(/id="([^"]+)"/g))ids[hit[1]]=node('id');
ids.data.textContent=html.split('application/json">')[1].split('</script>')[0];
const document={getElementById:id=>ids[id],createElement:node,createElementNS:(_,t)=>node(t)};
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document,window:{}});
console.log(ids.title.textContent,ids.tie.textContent,ids.counts2.textContent);
const s=JSON.parse(ids.data.textContent).s;
for (const q of [0,100,500,970,1000]){ids.slider.value=q;ids.slider.oninput();
const expected=(q/1000)*s.same+(1-q/1000)*s.cross;
assert(Math.abs(+ids.value.textContent-expected)<1e-5);
assert(ids.winner.textContent.startsWith(Math.abs(expected)<=s.tolerance?'Tie':expected>0?'Candidate':'Reference'));}
assert(ids.matrix.children[0].children.length==s.labels.length+1);
assert(ids.summary.children[0].children.length==4);assert(ids.blocks.children[0].children.length==s.blocks+1);
console.log('Slider and dynamic tables checked in Node.');
if(s.labels.length===2){
 const check=(n,val)=>{assert(ids.chosen.textContent.startsWith(n+' / '+s.blocks+' crossed'));
   assert(ids.chosen.textContent.endsWith(Math.abs(val)<=s.tolerance?'Tie':val>0?'Candidate leads':'Reference leads'))}
 check(0,s.same);ids.swap.onclick();check(s.blocks,s.cross);ids.reset.onclick();check(0,s.same);
 if(s.first_opposite_count!=null){ids.first.onclick();check(s.first_opposite_count,-s.same)}
 console.log('Block switches verified.');
}
