// Static build only (a module worker): runs the JSON API of server.py in Pyodide (Python compiled
// to WebAssembly), so the GUI needs no server. Messages from local.js: {id, path, body};
// replies: {id, status, text}; while starting: {loading: text or null}, or {fatal: message}.
const params = new URL(self.location).searchParams;
const PYODIDE = params.get('pyodide'), PACKAGE = params.get('package');

async function init() {
  postMessage({ loading: 'Loading the Python runtime…' });
  const { loadPyodide } = await import(`${PYODIDE}pyodide.mjs`);
  const py = await loadPyodide({ indexURL: PYODIDE });
  postMessage({ loading: 'Loading numpy…' });
  await py.loadPackage(['numpy']);
  postMessage({ loading: 'Loading xPDFsim…' });
  const zip = await fetch(PACKAGE);
  if (!zip.ok) throw new Error(`${PACKAGE}: HTTP ${zip.status}`);
  py.unpackArchive(await zip.arrayBuffer(), 'zip', { extractDir: '/home/pyodide' });
  py.runPython(`
import sys
sys.path.insert(0, '/home/pyodide')
from xPDFsim import server
`);
  const call = py.globals.get('server').call;
  postMessage({ loading: null });
  return call;
}

const ready = init();
ready.catch((e) => postMessage({ fatal: String((e && e.message) || e) }));

self.onmessage = async ({ data }) => {
  let call;
  try { call = await ready; } catch (e) { return; }
  const res = call(data.path, data.body);
  const [status, text] = res.toJs();
  res.destroy();
  postMessage({ id: data.id, status, text });
};
