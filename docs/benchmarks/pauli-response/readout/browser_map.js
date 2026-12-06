// One worker per block. No warmup sampling on the first-call instances.
self.onmessage=async ({data:{cases,block}})=>{
  try {
    const bytes=await (await fetch('/map.wasm')).arrayBuffer();
    const mod=await WebAssembly.compile(bytes);
    const imports={env:{now:()=>performance.now()}};
    for(const {module,name} of WebAssembly.Module.imports(mod))
      (imports[module]??={})[name]??=()=>{throw Error(name)};
    let tick=Infinity, last=performance.now();
    for(let i=0;i<50000;i++){
      const now=performance.now();
      if(now>last)tick=Math.min(tick,now-last);
      last=now;
    }
    const rows=[];
    for(const c of cases){
      const buf=new TextEncoder().encode(c.fixture);
      const copies=c.rank===9?6:2;
      const first=(block+c.id)%2;
      const arms=[[],[]];
      for(let i=0;i<copies;i++)for(const arm of [first,1-first]){
        const w=new WebAssembly.Instance(mod,imports).exports;
        const p=w.input(buf.length);
        new Uint8Array(w.memory.buffer,p,buf.length).set(buf);
        w.prepare();
        arms[arm].push(w);
      }
      for(let rep=0;rep<5;rep++){
        const lead=(first+rep)%2;
        for(const arm of [lead,1-lead]){
          const group=arms[arm];
          const values=new Array(copies);
          const start=performance.now();
          for(let i=0;i<copies;i++)values[i]=group[i].sample(c.shots,c.kib*1024,arm);
          const ms=performance.now()-start;
          const [choice,payload,digest]=c.expected[arm];
          for(let i=0;i<copies;i++){
            if(group[i].choice()!==choice||group[i].payload()!==payload||payload>c.kib*1024||BigInt.asUintN(64,values[i]).toString()!==digest)
              throw Error('mismatch '+[c.id,arm,rep,i]);
          }
          rows.push([c.id,rep,arm,copies,ms,choice,payload,digest]);
        }
      }
    }
    self.postMessage({rows,block,tick,isolated:crossOriginIsolated,ua:navigator.userAgent});
  } catch(e){self.postMessage({error:String(e)+' '+e.stack});}
};
