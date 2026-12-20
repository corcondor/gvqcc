const fs=require('fs'),vm=require('vm'),assert=require('assert')
const ctx={}
vm.runInNewContext(fs.readFileSync(__dirname+'/branches.html','utf8').split('<script id="model">')[1].split('</script>')[0],ctx)
const hist={}
for(let x=0;x<131072;x++){
 const h=Array.from({length:17},(_,i)=>x>>i&1)
 const {m,c,T}=ctx.calc(h.slice(0,12),h.slice(12))
 const id=[m,c,T].join(',')
 hist[id]=(hist[id]||0)+1
}
for(const line of fs.readFileSync(__dirname+'/../inv26/branch_costs.csv','utf8').trim().split(/\r?\n/).slice(1)){
 const row=line.split(','),n=row.pop(),key=row.join(',')
 assert.equal(hist[key],Number(n));delete hist[key]
}
assert.equal(Object.keys(hist).length,0)
console.log('PASS 131072 assignments, all histogram bins')
