// A synchronous WASM call cannot process a cancellation message. Give each
// request a disposable worker so a deadline also interrupts non-yielding code.
export function solveAsync(input, { timeoutMs = 10000, signal } = {}) {
  return new Promise((resolve, reject) => {
    if (!Number.isInteger(timeoutMs) || timeoutMs < 1 || timeoutMs > 120000) {
      throw new RangeError("Süre 1 ile 120000 ms arasında olmalı.");
    }
    if (signal?.aborted) throw signal.reason;
    const worker = new Worker(new URL("./solver-worker.js", import.meta.url), { type: "module" });
    let done = false;
    function finish(callback, value) {
      if (done) return;
      done = true;
      clearTimeout(timer);
      signal?.removeEventListener("abort", abort);
      worker.terminate();
      callback(value);
    }
    const abort = () => finish(reject, signal.reason);
    const timer = setTimeout(() => finish(reject,
      new DOMException("Çözüm süresi doldu.", "TimeoutError")), timeoutMs);
    signal?.addEventListener("abort", abort, { once: true });
    worker.onmessage = ({ data }) => data.error
      ? finish(reject, new Error(data.error)) : finish(resolve, data.answer);
    worker.onerror = event => finish(reject, new Error(event.message || "Çözücü başlatılamadı."));
    worker.onmessageerror = () => finish(reject, new Error("Çözücü yanıtı okunamadı."));
    try {
      worker.postMessage(typeof input === "string" ? input : JSON.stringify(input));
    } catch (error) {
      finish(reject, error);
    }
  });
}
