/* Course site behaviour: theme, navigation drawer, copy buttons, contents
   scroll-spy and full-text search. No dependencies. Works from file:// too:
   the search index is a script, not a fetch. */
(function () {
  "use strict";

  var doc = document.documentElement;
  var root = doc.getAttribute("data-root") || "";

  function store(key, value) {
    try {
      if (value === undefined) return localStorage.getItem(key);
      if (value === null) localStorage.removeItem(key); else localStorage.setItem(key, value);
    } catch (e) { return null; }
  }

  /* ---------------------------------------------------------------- theme */
  var THEMES = ["auto", "light", "dark"];
  var themeBtn = document.querySelector(".theme-btn");
  function applyTheme(t) {
    if (t === "auto") delete doc.dataset.theme; else doc.dataset.theme = t;
    if (themeBtn) themeBtn.setAttribute("aria-label", "Colour theme: " + (t === "auto" ? "automatic" : t));
    if (themeBtn) themeBtn.title = "Colour theme: " + (t === "auto" ? "automatic" : t);
  }
  var theme = store("theme") || "auto";
  applyTheme(THEMES.indexOf(theme) < 0 ? "auto" : theme);
  if (themeBtn) themeBtn.addEventListener("click", function () {
    var cur = doc.dataset.theme || "auto";
    var next = THEMES[(THEMES.indexOf(cur) + 1) % THEMES.length];
    store("theme", next === "auto" ? null : next);
    applyTheme(next);
  });

  /* ------------------------------------------------------------ nav drawer */
  var navBtn = document.querySelector(".nav-toggle");
  function setNav(open) {
    document.body.classList.toggle("nav-open", open);
    if (navBtn) navBtn.setAttribute("aria-expanded", String(open));
  }
  if (navBtn) navBtn.addEventListener("click", function () {
    setNav(!document.body.classList.contains("nav-open"));
  });
  document.addEventListener("click", function (e) {
    if (!document.body.classList.contains("nav-open")) return;
    var sidebar = document.getElementById("sidebar");
    if (e.target.closest && (e.target.closest(".nav-toggle") || (sidebar.contains(e.target) && !e.target.closest("a")))) return;
    setNav(false);
  });
  var current = document.querySelector('.sidebar a[aria-current="page"]');
  if (current && current.scrollIntoView) current.scrollIntoView({ block: "center" });

  /* ---------------------------------------------------------- copy buttons */
  function copyText(text) {
    if (navigator.clipboard && window.isSecureContext) return navigator.clipboard.writeText(text);
    return new Promise(function (resolve, reject) {
      var ta = document.createElement("textarea");
      ta.value = text; ta.setAttribute("readonly", ""); ta.style.position = "fixed"; ta.style.opacity = "0";
      document.body.appendChild(ta); ta.select();
      try { document.execCommand("copy") ? resolve() : reject(); } catch (err) { reject(err); }
      document.body.removeChild(ta);
    });
  }
  document.querySelectorAll(".code").forEach(function (block) {
    var pre = block.querySelector("pre");
    if (!pre) return;
    var btn = document.createElement("button");
    btn.type = "button"; btn.className = "copy-btn"; btn.textContent = "Copy";
    btn.setAttribute("aria-label", "Copy to clipboard");
    btn.addEventListener("click", function () {
      var text = block.classList.contains("src")
        ? Array.prototype.map.call(pre.querySelectorAll(".ln"), function (ln) {
            var clone = ln.cloneNode(true); var a = clone.querySelector("a"); if (a) a.remove();
            return clone.textContent.replace(/\n$/, "");
          }).join("\n") + "\n"
        : pre.textContent;
      copyText(text).then(function () { btn.textContent = "Copied"; },
                          function () { btn.textContent = "Press Ctrl+C"; });
      setTimeout(function () { btn.textContent = "Copy"; }, 1600);
    });
    block.classList.add("has-copy");
    block.appendChild(btn);
  });

  /* ------------------------------------------------- contents scroll-spy */
  var tocLinks = Array.prototype.slice.call(document.querySelectorAll(".rail .toc a"));
  if (tocLinks.length && "IntersectionObserver" in window) {
    var byId = {};
    tocLinks.forEach(function (a) { byId[decodeURIComponent(a.hash.slice(1))] = a; });
    var heads = Object.keys(byId).map(function (id) { return document.getElementById(id); }).filter(Boolean);
    var visible = {};
    var setActive = function (id) {
      tocLinks.forEach(function (a) { a.classList.remove("active"); });
      document.querySelectorAll(".rail .toc li.open").forEach(function (li) { li.classList.remove("open"); });
      var a = byId[id]; if (!a) return;
      a.classList.add("active");
      var li = a.closest("li");
      while (li) { li.classList.add("open"); li = li.parentElement && li.parentElement.closest("li"); }
      var top = a.closest(".toc > ul > li"); if (top) top.classList.add("open");
      var rail = document.querySelector(".rail");
      if (rail) {
        var r = a.getBoundingClientRect(), rr = rail.getBoundingClientRect();
        if (r.top < rr.top + 40 || r.bottom > rr.bottom - 40) rail.scrollTop += r.top - rr.top - rr.height / 3;
      }
    };
    var obs = new IntersectionObserver(function (entries) {
      entries.forEach(function (en) { visible[en.target.id] = en.isIntersecting; });
      // the active section is the last heading above the reading line
      var line = window.innerHeight * 0.3, best = heads[0];
      for (var i = 0; i < heads.length; i++) {
        if (heads[i].getBoundingClientRect().top <= line) best = heads[i]; else break;
      }
      if (best) setActive(best.id);
    }, { rootMargin: "0px 0px -60% 0px", threshold: [0, 1] });
    heads.forEach(function (h) { obs.observe(h); });
  }

  /* ---------------------------------------------- print: open the answers */
  var closedForPrint = [];
  window.addEventListener("beforeprint", function () {
    closedForPrint = Array.prototype.filter.call(document.querySelectorAll(".prose details"), function (d) { return !d.open; });
    closedForPrint.forEach(function (d) { d.open = true; });
  });
  window.addEventListener("afterprint", function () {
    closedForPrint.forEach(function (d) { d.open = false; });
  });

  /* --------------------------------------------------------------- search */
  var overlay = document.querySelector(".search-overlay");
  var input = overlay && overlay.querySelector("input");
  var list = overlay && overlay.querySelector(".search-results");
  var openBtn = document.querySelector(".search-btn");
  var index = null, loading = false, selected = -1, lastFocus = null;

  function norm(s) {
    return s.toLowerCase().normalize("NFD").replace(/[̀-ͯ]/g, "");
  }
  function loadIndex(cb) {
    if (index) return cb();
    if (loading) return;
    loading = true;
    var s = document.createElement("script");
    s.src = root + "assets/search-index.js";
    s.onload = function () {
      index = (window.SEARCH_INDEX || []).map(function (e) {
        return { e: e, t: norm(e.t), p: norm(e.p + " " + e.c), x: norm(e.x) };
      });
      cb();
    };
    s.onerror = function () { list.innerHTML = '<li class="search-empty">Search index could not be loaded.</li>'; };
    document.head.appendChild(s);
  }
  function openSearch() {
    if (!overlay) return;
    lastFocus = document.activeElement;
    overlay.hidden = false;
    document.body.style.overflow = "hidden";
    input.focus(); input.select();
    loadIndex(run);
  }
  function closeSearch() {
    if (!overlay || overlay.hidden) return;
    overlay.hidden = true;
    document.body.style.overflow = "";
    if (lastFocus && lastFocus.focus) lastFocus.focus();
  }
  function esc(s) {
    return s.replace(/[&<>"]/g, function (c) { return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]; });
  }
  function highlight(text, terms) {
    var out = esc(text);
    terms.forEach(function (t) {
      if (t.length < 2) return;
      var re = new RegExp("(" + t.replace(/[.*+?^${}()|[\]\\]/g, "\\$&") + ")", "ig");
      out = out.replace(re, "<mark>$1</mark>");
    });
    return out;
  }
  function snippet(raw, nx, term) {
    var i = term ? nx.indexOf(term) : -1;
    if (i < 0) return raw.slice(0, 160) + (raw.length > 160 ? "…" : "");
    var a = Math.max(0, i - 70), b = Math.min(raw.length, i + 110);
    return (a > 0 ? "…" : "") + raw.slice(a, b) + (b < raw.length ? "…" : "");
  }
  function score(item, terms) {
    var s = 0;
    for (var i = 0; i < terms.length; i++) {
      var t = terms[i], inT = item.t.indexOf(t), inP = item.p.indexOf(t), inX = item.x.indexOf(t);
      if (inT < 0 && inP < 0 && inX < 0) return 0;
      if (inT === 0) s += 12; else if (inT > 0) s += 8;
      if (inP >= 0) s += 2;
      if (inX >= 0) {
        var n = 0, k = inX;
        while (k >= 0 && n < 6) { n++; k = item.x.indexOf(t, k + t.length); }
        s += 1 + n;
      }
    }
    if (!item.e.u.indexOf || item.e.u.indexOf("#") < 0) s += 1; // page-level hit
    return s;
  }
  function run() {
    if (!index) return;
    var q = norm(input.value.trim());
    selected = -1;
    if (!q) { list.innerHTML = ""; return; }
    var terms = q.split(/[^\p{L}\p{N}_+#.-]+/u).filter(Boolean);
    if (!terms.length) { list.innerHTML = ""; return; }
    var hits = [];
    for (var i = 0; i < index.length; i++) {
      var sc = score(index[i], terms);
      if (sc > 0) hits.push([sc, index[i]]);
    }
    hits.sort(function (a, b) { return b[0] - a[0]; });
    hits = hits.slice(0, 40);
    if (!hits.length) {
      list.innerHTML = '<li class="search-empty">No results for “' + esc(input.value.trim()) + '”.</li>';
      return;
    }
    list.innerHTML = hits.map(function (h, n) {
      var e = h[1].e;
      var where = [e.c, e.p].filter(Boolean).join(" · ");
      return '<li role="option" id="sr-' + n + '" aria-selected="false"><a href="' + esc(root + e.u) + '">' +
        '<span class="sr-title">' + highlight(e.t, terms) + "</span>" +
        (where ? '<span class="sr-where">' + esc(where) + "</span>" : "") +
        (e.x ? '<span class="sr-snip">' + highlight(snippet(e.x, h[1].x, terms[0]), terms) + "</span>" : "") +
        "</a></li>";
    }).join("");
    move(0);
  }
  function move(to) {
    var items = list.querySelectorAll("li[role=option]");
    if (!items.length) return;
    if (selected >= 0 && items[selected]) items[selected].setAttribute("aria-selected", "false");
    selected = (to + items.length) % items.length;
    items[selected].setAttribute("aria-selected", "true");
    input.setAttribute("aria-activedescendant", items[selected].id);
    items[selected].scrollIntoView({ block: "nearest" });
  }
  if (overlay) {
    var timer = null;
    input.addEventListener("input", function () { clearTimeout(timer); timer = setTimeout(run, 60); });
    input.addEventListener("keydown", function (e) {
      if (e.key === "ArrowDown") { e.preventDefault(); move(selected + 1); }
      else if (e.key === "ArrowUp") { e.preventDefault(); move(selected - 1); }
      else if (e.key === "Enter") {
        var a = list.querySelector('li[aria-selected="true"] a');
        if (a) { e.preventDefault(); closeSearch(); window.location.href = a.href; }
      }
    });
    overlay.addEventListener("click", function (e) {
      if (e.target === overlay) closeSearch();
      if (e.target.closest && e.target.closest(".search-results a")) closeSearch();
    });
    if (openBtn) openBtn.addEventListener("click", openSearch);
  }
  document.addEventListener("keydown", function (e) {
    var typing = /^(INPUT|TEXTAREA|SELECT)$/.test(e.target.tagName) || e.target.isContentEditable;
    if (e.key === "Escape") { closeSearch(); setNav(false); return; }
    if ((e.key === "k" || e.key === "K") && (e.metaKey || e.ctrlKey)) { e.preventDefault(); openSearch(); return; }
    if (e.key === "/" && !typing && !e.metaKey && !e.ctrlKey && !e.altKey) { e.preventDefault(); openSearch(); }
  });
})();
