// Runs stemloc (stemloc.js + stemloc.wasm) off the main thread.
//
// Message in:  {input, filename, args}
// Messages out: {type: 'log', text}                      a line of standard error
//               {type: 'done', status, stdout, files}    files: {name: text} of the
//                                                        posterior matrices written
//               {type: 'error', message}

importScripts('stemloc.js');

// Compile the WebAssembly once; each run gets a fresh instance, so that no
// state carries over from one run to the next.
let compiled = null;
function compiledModule() {
  if (!compiled)
    compiled = WebAssembly.compileStreaming(fetch('stemloc.wasm'));
  return compiled;
}

self.onmessage = async (event) => {
  const { input, filename, args } = event.data;
  const stdout = [];
  try {
    const wasm = await compiledModule();
    const mod = await createStemloc({
      thisProgram: 'stemloc',
      print: (text) => stdout.push(text),
      printErr: (text) => self.postMessage({ type: 'log', text }),
      instantiateWasm: (imports, receive) => {
        WebAssembly.instantiate(wasm, imports).then((instance) => receive(instance, wasm));
        return {};
      },
    });
    mod.FS.mkdir('/run');
    mod.FS.chdir('/run');
    mod.FS.writeFile(filename, input);

    let status = 0;
    try {
      status = mod.callMain([...args, filename]);
    } catch (e) {
      if (e && e.name === 'ExitStatus') status = e.status;
      else throw e;
    }

    const files = {};
    for (const name of mod.FS.readdir('/run'))
      if (name.startsWith('align-') || name.startsWith('fold-'))
        files[name] = mod.FS.readFile(name, { encoding: 'utf8' });

    self.postMessage({ type: 'done', status, stdout: stdout.join('\n'), files });
  } catch (e) {
    self.postMessage({ type: 'error', message: String(e && e.message ? e.message : e) });
  }
};
