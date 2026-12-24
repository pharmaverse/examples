// Shinylive 0.11.0
// Copyright 2026 Posit, PBC
import {
  __commonJS
} from "./chunk-DLFDMNPU.js";

// node_modules/ws/browser.js
var require_browser = __commonJS({
  "node_modules/ws/browser.js"(exports, module) {
    module.exports = function() {
      throw new Error(
        "ws does not work in the browser. Browser clients must use the native WebSocket object"
      );
    };
  }
});
export default require_browser();
