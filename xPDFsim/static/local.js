// Static build only: the API of server.py, answered by Python in a Web Worker (worker.js) instead
// of a server. Requests are answered one after the other.
export function start() {
  const status = document.getElementById('pyStatus');
  const { pyodide, package: pkg } = document.documentElement.dataset;
  const worker = new Worker(`worker.js?${new URLSearchParams({ pyodide, package: pkg })}`, { type: 'module' });
  const pending = new Map();
  let seq = 0, fatal = null;

  worker.onmessage = ({ data }) => {
    if ('loading' in data) {
      status.hidden = !data.loading;
      status.textContent = data.loading || '';
      return;
    }
    if (data.fatal) {
      fatal = new Error(`The Python runtime could not be started: ${data.fatal}`);
      status.hidden = false;
      status.textContent = fatal.message;
      pending.forEach((p) => p.reject(fatal));
      pending.clear();
      return;
    }
    const p = pending.get(data.id);
    pending.delete(data.id);
    try { p.resolve(JSON.parse(data.text)); } catch (e) { p.reject(new Error(`Invalid reply: ${e.message}`)); }
  };

  return (path, body) => {
    if (fatal) return Promise.reject(fatal);
    return new Promise((resolve, reject) => {
      const id = ++seq;
      pending.set(id, { resolve, reject });
      worker.postMessage({ id, path, body: JSON.stringify(body) });
    });
  };
}
