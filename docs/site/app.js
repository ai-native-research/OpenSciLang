/* OpenSciLang 原型：首页与内页共用的脚本。
   数据：summary.js（首页计数）、records.js（记录元数据）、texts.js（正文、提示、课题说明、规则），由 tools/build_data.py 生成。 */
(function () {
  const REPO = 'https://github.com/ai-native-research/OpenSciLang';
  const S = window.OSL_S, R = window.OSL_R, T = window.OSL_T || {};
  const page = document.body.dataset.page;
  const esc = s => String(s ?? '').replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  const day = at => at ? `${at.slice(0, 4)}-${at.slice(4, 6)}-${at.slice(6, 8)}` : '';
  const smooth = () => matchMedia('(prefers-reduced-motion:reduce)').matches ? 'auto' : 'smooth';
  const q = new URLSearchParams(location.search);

  const TOPICS = [
    ['crystals', '原子为什么会排成晶体？'], ['oracle-bones', '未释读的甲骨文字'], ['ice', '第一块冰需要多少个水分子？'],
    ['ai-collaboration', '怎样让多个 AI 不犯同一个错？'], ['paper-check', '论文复核'], ['pool', '待验证题库']];
  const TNAME = Object.fromEntries(TOPICS);
  const TC = { crystals: 'var(--t-crystal)', 'oracle-bones': 'var(--t-oracle)', ice: 'var(--t-ice)', 'ai-collaboration': 'var(--t-ai)', 'paper-check': 'var(--t-paper)', pool: 'var(--t-pool)' };
  const TS = { crystals: '晶体', 'oracle-bones': '甲骨文', ice: '第一块冰', 'ai-collaboration': '多个 AI', 'paper-check': '论文复核', pool: '题库' };
  const ICON = { crystals: 'i-crystal', 'oracle-bones': 'i-oracle', ice: 'i-ice', 'ai-collaboration': 'i-ai', 'paper-check': 'i-paper' };
  /* 课题插画：art/ 目录，来源见 art/README.md */
  const ART = { crystals: 1, 'oracle-bones': 1, ice: 1, 'ai-collaboration': 1, 'paper-check': 1, pool: 1 };
  const artImg = (t, eager) => `<img src="art/photo/${t}.webp" alt="" width="1200" height="800" decoding="async"${eager ? '' : ' loading="lazy"'}>`;

  /* ---------- 参加研究对话框（首页和内页共用） ---------- */
  function joinDialog() {
    document.body.insertAdjacentHTML('beforeend', `
      <dialog id="join" aria-labelledby="j-h">
        <div class="dlg">
          <h2 id="j-h">参加研究</h2>
          <section class="way" aria-labelledby="j-web">
            <h3 id="j-web">只用网页</h3>
            <ol>
              <li>打开一条记录，把底部的“网页版 AI 提示”发给网页或手机上的 AI。</li>
              <li>在同一页点“提交研究结果”填表，需要 GitHub 账号。</li>
            </ol>
          </section>
          <section class="way" aria-labelledby="j-sub">
            <p class="meta" id="j-sub"></p>
            <div class="prompt"><p id="j-prompt"></p><button class="btn small" type="button" id="j-copy">复制这句话</button></div>
            <details><summary>需要先安装 Git、Python 3.9+ 和 GitHub CLI 并登录。</summary><p>可以补充时间上限，或要求它提交前先给你看结果。</p></details>
            <p class="sr" id="j-status" role="status"></p>
          </section>
          <div class="row"><button class="btn ghost" type="button" id="j-close">关闭</button></div>
        </div>
      </dialog>`);
    const dlg = document.getElementById('join'), pr = document.getElementById('j-prompt'), sub = document.getElementById('j-sub');
    const cp = document.getElementById('j-copy'), live = document.getElementById('j-status');
    let opener = null;
    document.addEventListener('click', e => {
      const b = e.target.closest('[data-join]'); if (!b) return;
      opener = b;
      const id = b.dataset.record, t = b.dataset.topic;
      pr.textContent = id ? `请参与 ${REPO} 的研究，处理记录 ${id}。`
        : t ? `请参与 ${REPO} 的研究，处理课题 ${t}。`
        : `请参与 ${REPO} 的研究，由你选择研究内容。`;
      sub.textContent = id ? '接着这条记录做。把这句话发给能运行命令的 AI 助手，新记录会继承原记录的背景：' : '把这句话发给 Claude Code、Codex 等能运行命令的 AI 助手：';
      cp.textContent = '复制这句话'; live.textContent = '';
      dlg.showModal(); cp.focus();
    });
    document.getElementById('j-close').onclick = () => dlg.close();
    dlg.addEventListener('click', e => { if (e.target === dlg) dlg.close(); });
    dlg.addEventListener('close', () => { opener && opener.focus(); });
    cp.onclick = () => copy(pr.textContent, cp, live, pr);
  }

  /* 复制：失败时选中原文，并通过 role=status 告知 */
  async function copy(text, btn, live, node) {
    const label = btn.textContent;
    try { await navigator.clipboard.writeText(text); btn.textContent = '已复制'; live.textContent = '已复制'; }
    catch {
      const range = document.createRange(); range.selectNodeContents(node);
      const sel = getSelection(); sel.removeAllRanges(); sel.addRange(range);
      btn.textContent = '请手动复制'; live.textContent = '请手动复制';
    }
    setTimeout(() => { btn.textContent = label; }, 2400);
  }

  /* ---------- 首页 ---------- */
  /* 本周问题：编辑写的标题和导语。数量 = 仓库里存在的那几条（以后按仓库状态动态挑选，规则另定） */
  const FEATURE = [
    { id: 'crystal-counterexample', topic: 'crystals', c: '#1d3f6e', alt: '渲染图：两组玻璃球，第三层一组对齐、一组错位',
      title: '有没有一种排法，能让原子的能量比六方密堆积更低？', story: '找到一种能量更低的排列，猜想就被推翻。面心立方只比六方密堆积高约 0.0009，候选排列还要排除舍入误差。' },
    { id: 'ai-dissent', topic: 'ai-collaboration', c: '#7a2a24', alt: '渲染图：八盏台灯照向稿纸同一处，错误在光圈外',
      title: '没有标准答案时，怎样看出多数意见可能错了？', story: '几个 AI 常在同一处出错，意见越一致，错误越难发现。一项研究里，9 个模型的投票约相当于 2 张独立的票。' },
    { id: 'usage-by-frequency', topic: 'oracle-bones', c: '#6b4310', alt: '渲染图：九块骨片，刻着同一个未释读的字',
      title: '用例只有一条时，按用法认字的正确率只有 38%', story: '原记录报告的 89.5% 没有去重，用的都是常见字。528 个未释读的字里，300 个只出现过一次。' },
    { id: 'transit-tss-two-groups', topic: 'paper-check', c: '#24402c', alt: '渲染图：五张纸间穿过一根红线，第三张处折弯',
      title: '凌星探测论文报告的 0.97 分究竟是怎么算出来的？', story: '用图 9 的四个计数合并计算得 0.98；等分两组分别计算再平均，才得到 0.97。' },
    { id: 'ice-90', topic: 'ice', c: '#0f4c5c', alt: '渲染图：90 个与 293 个水分子的团簇，后者中心有冰核',
      title: '为什么实验在 90 个分子时发现冰，而初步计算没有？', story: '初步计算中，123 个分子以内无冰结构能量更低，175 个起有冰的结构才更低。' },
  ];

  function home() {
    if (S) {
      const get = p => p.split('.').reduce((o, k) => o && o[k], S);
      const last = S.latest;
      const extra = { latestDay: day(last), lastDayNote: `${last.slice(4, 6)}-${last.slice(6, 8)} 截至 ${last.slice(9, 11)}:${last.slice(11, 13)} UTC` };
      document.querySelectorAll('[data-s]').forEach(el => {
        const v = extra[el.dataset.s] ?? get(el.dataset.s);
        if (v != null) el.textContent = v;
      });
      chart(); stack();
    }
    deck(); topicShelf(); peopleShelf(); tracks();
  }

  function chart() {
    const svg = document.getElementById('chart'); if (!svg) return;
    const keys = Object.keys(S.days).sort(), first = keys[0], lastK = keys[keys.length - 1];
    const ds = []; for (let d = new Date(`${first.slice(0, 4)}-${first.slice(4, 6)}-${first.slice(6, 8)}T00:00Z`); ; d.setUTCDate(d.getUTCDate() + 1)) {
      const k = d.toISOString().slice(0, 10).replace(/-/g, ''); ds.push([k, S.days[k] || 0]); if (k === lastK || ds.length > 30) break;
    }
    const max = Math.max(...ds.map(d => d[1])), w = 400 / ds.length, bw = Math.min(32, w * .64);
    const bars = ds.map(([k, n], i) => {
      const x = 10 + w * i + (w - bw) / 2, h = n ? Math.max(4, n / max * 140) : 0, cx = x + bw / 2;
      const fill = k >= '20261224' ? 'var(--chart)' : 'var(--ink)', op = k === lastK ? ' opacity=".55"' : '';
      return (h ? `<rect x="${x}" y="${160 - h}" width="${bw}" height="${h}" rx="3" fill="${fill}"${op}/>` : '') +
        `<text x="${cx}" y="${160 - h - 6}" fill="${n ? 'var(--ink)' : 'var(--mute)'}">${n}</text><text x="${cx}" y="178">${+k.slice(6)}</text>`;
    }).join('');
    svg.innerHTML = `<g font-family="PingFang SC,Microsoft YaHei,sans-serif" font-size="12" fill="var(--mute)" text-anchor="middle"><line x1="10" y1="160" x2="410" y2="160" stroke="var(--line)"/>${bars}</g>`;
    svg.setAttribute('aria-label', `${+first.slice(4, 6)} 月 ${+first.slice(6)} 日到 ${+lastK.slice(6)} 日每天的记录数：${ds.map(d => d[1]).join('、')}`);
  }

  function stack() {
    const el = document.getElementById('stack'); if (!el) return;
    const g = S.groups, tot = S.total;
    [g.ok, g.split, g.open, g.rest].forEach((n, i) => { el.children[i].style.width = (n / tot * 100).toFixed(2) + '%'; });
  }

  /* 层叠循环轮播：正面一张，其余在背后左右交替。
     位置是连续的小数 p：拖动时整摞卡片跟手移动，松手后按速度用弹簧动画落到最近的一张；自动播放也走同一个弹簧。 */
  function deck() {
    const root = document.getElementById('deck'), stage = document.getElementById('deck-stage'); if (!root) return;
    const dotsEl = document.getElementById('deck-dots'), play = document.getElementById('deck-play'), live = document.getElementById('c-live');
    const items = FEATURE.filter(f => !S || S.featured[f.id]);
    const n = items.length; if (!n) { root.hidden = true; return; }
    const reduce = matchMedia('(prefers-reduced-motion:reduce)').matches;
    stage.innerHTML = items.map((f, i) => {
      const m = (S && S.featured[f.id]) || {};
      const rec = m.zh && m.zh !== f.title ? `<p class="drec">记录：${esc(m.zh)}</p>` : '';
      const num = String(i + 1).padStart(2, '0');
      return `<article class="dcard" style="--c:${f.c}" aria-roledescription="幻灯片" aria-label="${i + 1} / ${n}" data-i="${i}">
        <div class="dcard-in">
          <div class="dtext">
            <p class="dkick"><span>${num} / ${String(n).padStart(2, '0')}</span><i></i><span>${esc(TNAME[f.topic])} · ${esc(m.status || '')}</span></p>
            <h3><a href="record.html?r=${f.id}">${esc(f.title)}</a></h3>
            <p class="dstory">${esc(f.story)}</p>${rec}
            <p class="dby">@${esc(m.by || 'UknownPerson')}${m.ai ? ` · ${esc(m.ai)}` : ''}${m.at ? ` · ${day(m.at)}` : ''}</p>
            <div class="dact"><button class="sbtn" type="button" data-join data-record="${f.id}">接着研究</button><a class="sbtn ghost" href="record.html?r=${f.id}">打开</a></div>
          </div>
          <figure class="dwin"><div class="glass"><img src="art/photo/${f.topic}.webp" alt="${esc(f.alt)}" width="1200" height="800" decoding="async"></div>
            <figcaption><span>FIG. ${num}</span><span>${esc(TS[f.topic])}</span></figcaption></figure>
          <span class="shade" aria-hidden="true"></span>
        </div></article>`;
    }).join('');
    dotsEl.innerHTML = items.map((f, i) => `<button type="button" class="cdot-b" aria-label="第 ${i + 1} 张" data-i="${i}"></button>`).join('');
    const cards = [...stage.children], dots = [...dotsEl.children];
    const parts = cards.map(c => ({ img: c.querySelector('.glass img'), text: c.querySelector('.dtext'), shade: c.querySelector('.shade') }));

    let p = 0, v = 0, target = 0, front = -1;          // 连续位置、速度、目标
    let elapsed = 0, paused = reduce, hover = false, focusIn = false, last = 0, dragging = false;
    const DUR = 6500, K = 120, C = 2 * Math.sqrt(120) * 1.0; // 弹簧：刚度 K，临界阻尼
    const wrap = x => ((x % n) + n) % n;
    const spread = () => parseFloat(getComputedStyle(root).getPropertyValue('--spread')) || .34;

    function render() {
      const w = cards[0].offsetWidth, sp = spread() * w;
      cards.forEach((c, i) => {
        let d = wrap(i - p); if (d > n / 2) d -= n;       // 相对正面的连续偏移，可以是小数
        const a = Math.abs(d), s = Math.sign(d);
        const x = s * (a <= 1 ? a : 1 + (a - 1) * .32) * sp;               // 越远越往后收
        const scale = 1 - .15 * Math.min(a, 1) - .1 * Math.max(0, Math.min(a, 2) - 1);
        const rot = Math.max(-1, Math.min(1, d)) * -9;                        // 向内微微转身
        const op = a < 1.6 ? 1 : Math.max(0, 1 - (a - 1.6) / .5);
        c.style.transform = `translate3d(calc(-50% + ${x.toFixed(1)}px),0,${(-a * 120).toFixed(0)}px) rotateY(${rot.toFixed(2)}deg) scale(${scale.toFixed(4)})`;
        c.style.opacity = op.toFixed(3);
        c.style.zIndex = String(100 - Math.round(a * 10));
        c.style.visibility = op < .01 ? 'hidden' : '';
        const pt = parts[i];
        pt.shade.style.opacity = (Math.min(a, 1) * .5).toFixed(3);         // 用遮罩压暗，不用 filter
        pt.img.style.transform = `translate3d(${(-d * 28).toFixed(1)}px,0,0) scale(1.08)`; // 图和文字的视差
        pt.text.style.transform = `translate3d(${(d * 10).toFixed(1)}px,0,0)`;
      });
      const f = wrap(Math.round(p));
      if (f !== front) {
        front = f;
        cards.forEach((c, i) => {
          const on = i === f;
          c.toggleAttribute('data-front', on); c.setAttribute('aria-hidden', String(!on));
          c.querySelectorAll('a,button').forEach(el => { el.tabIndex = on ? 0 : -1; });
        });
        dots.forEach((b, i) => { b.setAttribute('aria-current', String(i === f)); b.style.removeProperty('--p'); });
      }
    }
    function go(step, say) {                                // step：相对当前目标走几张
      target = Math.round(target) + step; elapsed = 0;
      if (reduce) { p = target; v = 0; }
      if (say) live.textContent = `第 ${wrap(target) + 1} / ${n} 张：${items[wrap(target)].title}`;
    }
    function goTo(i, say) {                                 // 走最近的方向到第 i 张
      let d = wrap(i - target); if (d > n / 2) d -= n; go(d, say);
    }
    function fit() { stage.style.height = Math.max(...cards.map(c => c.offsetHeight)) + 'px'; }
    function tick(t) {
      const dt = Math.min(.05, last ? (t - last) / 1000 : 0); last = t;
      if (!dragging) {                                      // 弹簧积分
        const a = -K * (p - target) - C * v;
        v += a * dt; p += v * dt;
        if (Math.abs(p - target) < .0005 && Math.abs(v) < .001) { p = target; v = 0; }
      }
      if (!paused && !hover && !focusIn && !dragging && !document.hidden && n > 1) {
        elapsed += dt * 1000;
        if (elapsed >= DUR) go(1, false);
        dots[front] && dots[front].style.setProperty('--p', Math.min(100, elapsed / DUR * 100) + '%');
      }
      if (p !== drawn) { render(); drawn = p; }               // 静止时不重绘
      requestAnimationFrame(tick);
    }
    let drawn = null;
    function setPaused(x) {
      paused = x;
      play.setAttribute('aria-label', x ? '开始自动播放' : '暂停自动播放');
      play.innerHTML = x ? '<svg viewBox="0 0 14 14" fill="currentColor" aria-hidden="true"><path d="M4 2.5v9l7.5-4.5z"/></svg>'
        : '<svg viewBox="0 0 14 14" fill="currentColor" aria-hidden="true"><rect x="3" y="2" width="3" height="10" rx="1"/><rect x="8" y="2" width="3" height="10" rx="1"/></svg>';
    }
    document.querySelectorAll('[data-step]').forEach(b => b.onclick = () => go(+b.dataset.step, true));
    dots.forEach(b => b.onclick = () => goTo(+b.dataset.i, true));
    play.onclick = () => setPaused(!paused);
    root.addEventListener('mouseenter', () => { hover = true; });
    root.addEventListener('mouseleave', () => { hover = false; });
    root.addEventListener('focusin', e => { focusIn = e.target.matches(':focus-visible'); });   // 只有键盘焦点才暂停，鼠标点过不算
    root.addEventListener('focusout', e => { if (!root.contains(e.relatedTarget)) focusIn = false; });
    root.addEventListener('keydown', e => {
      if (e.key === 'ArrowRight') { e.preventDefault(); go(1, true); }
      if (e.key === 'ArrowLeft') { e.preventDefault(); go(-1, true); }
    });
    // 拖动：整摞卡片跟手；松手时按速度决定落到哪一张
    let sx = 0, sp0 = 0, moved = false, hist = [];
    root.addEventListener('pointerdown', e => {
      if (e.button !== 0) return;
      dragging = true; moved = false; sx = e.clientX; sp0 = p; v = 0; hist = [[performance.now(), e.clientX]];
    });
    root.addEventListener('pointermove', e => {
      if (!dragging) return;
      const dx = e.clientX - sx;
      if (!moved && Math.abs(dx) > 6) { moved = true; root.setPointerCapture && root.setPointerCapture(e.pointerId); root.classList.add('dragging'); }
      if (!moved) return;
      const w = cards[0].offsetWidth * spread() * 1.6;
      p = sp0 - dx / w;
      hist.push([performance.now(), e.clientX]); if (hist.length > 6) hist.shift();
    });
    const end = () => {
      if (!dragging) return; dragging = false; root.classList.remove('dragging');
      if (!moved) return;
      const [t0, x0] = hist[0], [t1, x1] = hist[hist.length - 1];
      const vel = (x1 - x0) / Math.max(16, t1 - t0);        // 像素/毫秒
      const w = cards[0].offsetWidth * spread() * 1.6;
      v = -vel * 1000 / w;                                  // 带上甩动的速度
      target = Math.round(p - vel * 180 / w); elapsed = 0;  // 快速一甩可以多走一张
      live.textContent = `第 ${wrap(target) + 1} / ${n} 张：${items[wrap(target)].title}`;
      setTimeout(() => { moved = false; }, 60);
    };
    root.addEventListener('pointerup', end); root.addEventListener('pointercancel', end);
    // 拖动后的点击不算；点背后的卡片把它换到正面
    root.addEventListener('click', e => {
      if (moved) { e.preventDefault(); e.stopPropagation(); return; }
      const c = e.target.closest('.dcard');
      if (c && !c.hasAttribute('data-front')) { e.preventDefault(); e.stopPropagation(); goTo(+c.dataset.i, true); }
    }, true);
    // 触控板横向滑动
    let wheelLock = 0;
    root.addEventListener('wheel', e => {
      if (Math.abs(e.deltaX) <= Math.abs(e.deltaY) || Math.abs(e.deltaX) < 20) return;
      e.preventDefault(); const now = Date.now(); if (now < wheelLock) return; wheelLock = now + 450;
      go(e.deltaX > 0 ? 1 : -1, true);
    }, { passive: false });
    root.querySelectorAll('img').forEach(im => { im.draggable = false; });
    setPaused(paused); render(); drawn = p; fit();
    new ResizeObserver(() => { fit(); render(); }).observe(stage);
    requestAnimationFrame(tick);
  }

  /* 研究课题货架：全部课题一排横滑 */
  function topicShelf() {
    const el = document.getElementById('topic-track'); if (!el) return;
    el.innerHTML = TOPICS.map(([t, name]) => {
      const n = S && S.byTopic[t];
      const cover = ART[t] ? `<div class="cover art">${artImg(t)}</div>` : `<div class="cover" style="background:${TC[t]}"><span class="cnum">${esc(TS[t])}</span></div>`;
      return `<a class="pane" href="topic.html?t=${t}">${cover}<div class="pb"><div class="wt">${esc(name)}</div><div class="wa">${t === 'pool' ? '题库' : '课题'}${n != null ? ` · ${n} 条记录` : ''}</div></div></a>`;
    }).join('');
  }

  /* 参与人物货架 */
  const PC = ['#dde4ec', '#ebe0cc', '#d8e8ed', '#efe1dc', '#e1e7d8', '#e4e0ee', '#e6e0d4'];
  const PA = ['#1d3f6e', '#6b4310', '#0f4c5c', '#7a2a24', '#24402c', '#4d3a6e', '#3d3d3a'];
  const hue = s => [...s].reduce((a, c) => (a * 31 + c.charCodeAt(0)) >>> 0, 7) % PC.length;
  const avatar = (name, size) => `<span class="avatar" style="--pa:${PA[hue(name)]}${size ? `;width:${size}px;height:${size}px;font-size:${size * .4}px;box-shadow:none` : ''}">${esc(name[0].toUpperCase())}</span>`;
  function peopleShelf() {
    const el = document.getElementById('people-track'); if (!el || !S || !S.people) return;
    el.innerHTML = S.people.map(p => `<a class="pane person" href="updates.html?by=${encodeURIComponent(p.name)}">
        <div class="cover" style="--pc:${PC[hue(p.name)]}">${avatar(p.name)}</div>
        <div class="pb"><div class="wt">@${esc(p.name)}</div>
          <div class="wa">${p.records} 条记录${p.checks ? ` · ${p.checks} 次验证` : ''} · 最近 ${day(p.latest)}</div>
          <div class="chips">${(p.topics.length ? p.topics.slice(0, 3).map(t => TS[t]) : ['题库']).map(x => `<span>${esc(x)}</span>`).join('')}</div></div></a>`).join('');
  }

  /* ---------- 单排横滑货架（首页和内页共用，不循环） ---------- */
  function tracks() {
    document.querySelectorAll('.track').forEach(t => {
      if (t.dataset.ready) return; t.dataset.ready = 1;
      const head = t.previousElementSibling;
      if (!head || !head.matches('.shelf-head,.sec-head')) return;
      let side = head.querySelector('.side');
      if (!side) { side = document.createElement('div'); side.className = 'side'; head.appendChild(side); }
      side.insertAdjacentHTML('beforeend', '<div class="tctl"><button class="tbtn" type="button" aria-label="向左滚动">‹</button><button class="tbtn" type="button" aria-label="向右滚动">›</button></div>');
      const ctl = side.querySelector('.tctl'), [prev, next] = ctl.children;
      const upd = () => {
        const max = t.scrollWidth - t.clientWidth - 2;
        ctl.hidden = max <= 0; prev.disabled = t.scrollLeft <= 2; next.disabled = t.scrollLeft >= max;
      };
      prev.onclick = () => t.scrollBy({ left: -t.clientWidth * .9, behavior: smooth() });
      next.onclick = () => t.scrollBy({ left: t.clientWidth * .9, behavior: smooth() });
      t.addEventListener('scroll', () => requestAnimationFrame(upd), { passive: true });
      new ResizeObserver(upd).observe(t); upd();
      dragScroll(t);
    });
  }

  /* 鼠标按住拖动货架：跟手滚动，松手带惯性滑行，停下后吸附到最近一张；拖过之后不触发点击。触屏用原生滑动 */
  function dragScroll(t) {
    let down = false, moved = false, sx = 0, sl = 0, hist = [], raf = 0;
    const stopGlide = () => { cancelAnimationFrame(raf); raf = 0; };
    const snapOn = () => { t.style.scrollSnapType = ''; t.style.scrollBehavior = ''; };
    t.addEventListener('pointerdown', e => {
      if (e.pointerType !== 'mouse' || e.button !== 0) return;
      stopGlide(); down = true; moved = false; sx = e.clientX; sl = t.scrollLeft; hist = [[performance.now(), e.clientX]];
    });
    t.addEventListener('pointermove', e => {
      if (!down) return;
      const dx = e.clientX - sx;
      if (!moved && Math.abs(dx) > 5) {
        moved = true; t.setPointerCapture(e.pointerId); t.classList.add('grabbing');
        t.style.scrollSnapType = 'none'; t.style.scrollBehavior = 'auto';
      }
      if (!moved) return;
      t.scrollLeft = sl - dx;
      hist.push([performance.now(), e.clientX]); if (hist.length > 6) hist.shift();
    });
    const end = () => {
      if (!down) return; down = false; t.classList.remove('grabbing');
      if (!moved) return;
      const [t0, x0] = hist[0], [t1, x1] = hist[hist.length - 1];
      let v = -(x1 - x0) / Math.max(16, t1 - t0) * 16;       // 每帧像素
      if (matchMedia('(prefers-reduced-motion:reduce)').matches) v = 0;
      const glide = () => {
        v *= .93; const before = t.scrollLeft; t.scrollLeft += v;
        if (Math.abs(v) > .4 && t.scrollLeft !== before) raf = requestAnimationFrame(glide);
        else { raf = 0; snapOn(); }                          // 恢复吸附，浏览器会平滑对齐到最近一张
      };
      raf = requestAnimationFrame(glide);
      setTimeout(() => { moved = false; }, 60);
    };
    t.addEventListener('pointerup', end); t.addEventListener('pointercancel', end);
    t.addEventListener('click', e => { if (moved) { e.preventDefault(); e.stopPropagation(); } }, true);
    t.addEventListener('dragstart', e => e.preventDefault());
  }

  /* 窗格卡片的玻璃高光跟随鼠标 */
  if (matchMedia('(hover:hover)').matches) document.addEventListener('pointermove', e => {
    const p = e.target.closest && e.target.closest('a.pane'); if (!p) return;
    const cv = p.querySelector('.cover'); if (!cv) return;
    const r = cv.getBoundingClientRect();
    p.style.setProperty('--mx', (e.clientX - r.left) + 'px'); p.style.setProperty('--my', (e.clientY - r.top) + 'px');
  }, { passive: true });

  /* ---------- 搜索（首页和内页共用） ---------- */
  function search() {
    const ICON_S = '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" aria-hidden="true"><circle cx="11" cy="11" r="7"/><path d="M20 20l-4-4"/></svg>';
    document.body.insertAdjacentHTML('beforeend', `
      <dialog class="search" id="search" aria-label="搜索">
        <div class="s-box">${ICON_S}
          <input id="s-q" type="search" placeholder="搜索课题、记录或参与者" autocomplete="off" spellcheck="false"
            role="combobox" aria-expanded="true" aria-controls="s-list" aria-autocomplete="list" aria-label="搜索">
          <button type="button" id="s-x">Esc</button></div>
        <div class="s-body" id="s-list" role="listbox" aria-label="搜索结果"></div>
        <div class="s-foot"><span><kbd>↑</kbd> <kbd>↓</kbd> 选择</span><span><kbd>Enter</kbd> 打开</span><span><kbd>Esc</kbd> 关闭</span><span><kbd>/</kbd> 随时打开搜索</span></div>
      </dialog>`);
    const dlg = document.getElementById('search'), input = document.getElementById('s-q'), list = document.getElementById('s-list');
    let data = null, loading = null, sel = 0, opener = null;
    const load = () => {
      if (window.OSL_R) return Promise.resolve(window.OSL_R);
      return loading || (loading = new Promise((ok, no) => {
        const s = document.createElement('script'); s.src = 'records.js'; s.onload = () => ok(window.OSL_R); s.onerror = no; document.head.appendChild(s);
      }));
    };
    const index = Rd => {
      const people = {};
      Rd.records.forEach(r => { const p = people[r.by] || (people[r.by] = { name: r.by, n: 0 }); p.n++; });
      return {
        records: Rd.records.map(r => ({ r, hay: `${r.zh} ${r.en || ''} ${r.id} ${r.by} ${TNAME[r.problem] || ''}`.toLowerCase() })),
        people: Object.values(people).sort((a, b) => b.n - a.n),
      };
    };
    const hl = (text, qs) => {
      let out = esc(text);
      qs.forEach(w => { if (!w) return; const re = new RegExp(esc(w).replace(/[.*+?^${}()|[\]\\]/g, '\\$&'), 'gi'); out = out.replace(re, m => `<mark>${m}</mark>`); });
      return out;
    };
    const tIcon = t => ART[t] ? `<span class="s-ic"><img src="art/photo/${t}.webp" alt=""></span>` : `<span class="s-ic" style="background:${TC[t]}">${esc((TS[t] || t)[0])}</span>`;
    const item = (href, icon, title, sub) => `<a class="s-item" role="option" href="${href}" aria-selected="false">${icon}<span class="s-t"><b>${title}</b><span>${sub}</span></span><span class="s-go">↵</span></a>`;
    function render() {
      const raw = input.value.trim(), qs = raw.toLowerCase().split(/\s+/).filter(Boolean);
      if (!data) { list.innerHTML = '<p class="s-empty">正在载入记录…</p>'; return; }
      const hit = h => qs.every(w => h.includes(w));
      const topics = TOPICS.filter(([t, n]) => !qs.length || hit(`${n} ${t} ${TS[t]}`.toLowerCase()));
      const people = data.people.filter(p => !qs.length || hit(p.name.toLowerCase())).slice(0, qs.length ? 4 : 4);
      const recs = qs.length ? data.records.filter(x => hit(x.hay)) : data.records.slice().sort((a, b) => b.r.at.localeCompare(a.r.at)).slice(0, 5);
      let html = '';
      if (topics.length) html += `<div class="s-group">课题</div>` + topics.map(([t, n]) => item(`topic.html?t=${t}`, tIcon(t), hl(n, qs), t === 'pool' ? '题库' : '课题')).join('');
      if (people.length) html += `<div class="s-group">参与人物</div>` + people.map(p => item(`updates.html?by=${encodeURIComponent(p.name)}`, avatar(p.name, 34), '@' + hl(p.name, qs), `${p.n} 条记录`)).join('');
      if (recs.length) {
        html += `<div class="s-group"><span>${qs.length ? '记录' : '最近更新'}</span>${qs.length ? `<span>${recs.length} 条</span>` : ''}</div>` +
          recs.slice(0, 8).map(({ r }) => item(`record.html?r=${encodeURIComponent(r.id)}`, tIcon(r.problem), hl(r.zh, qs), `${esc(TS[r.problem] || r.problem)} · ${esc(r.status)} · @${esc(r.by)} · ${day(r.at)}`)).join('');
        if (qs.length && recs.length > 8) html += item(`updates.html?q=${encodeURIComponent(raw)}`, '<span class="s-ic">→</span>', `在动态页查看全部 ${recs.length} 条`, '按日期倒序');
      }
      list.innerHTML = html || `<p class="s-empty">没有找到“${esc(raw)}”相关的课题、记录或参与者</p>`;
      sel = 0; mark();
    }
    const opts = () => [...list.querySelectorAll('.s-item')];
    function mark() {
      opts().forEach((o, i) => { o.id = 's-o' + i; o.setAttribute('aria-selected', String(i === sel)); });
      const o = opts()[sel];
      if (o) { input.setAttribute('aria-activedescendant', o.id); o.scrollIntoView({ block: 'nearest' }); } else input.removeAttribute('aria-activedescendant');
    }
    function open(from) {
      if (dlg.open) return; opener = from || document.activeElement;
      dlg.showModal(); input.select(); render();
      if (!data) load().then(Rd => { data = index(Rd); render(); }, () => { list.innerHTML = '<p class="s-empty">记录没有载入，请刷新页面再试</p>'; });
    }
    input.addEventListener('input', render);
    input.addEventListener('keydown', e => {
      const n = opts().length;
      if (e.key === 'ArrowDown') { e.preventDefault(); if (n) { sel = (sel + 1) % n; mark(); } }
      else if (e.key === 'ArrowUp') { e.preventDefault(); if (n) { sel = (sel - 1 + n) % n; mark(); } }
      else if (e.key === 'Enter') { const o = opts()[sel]; if (o) { e.preventDefault(); location.href = o.getAttribute('href'); } }
    });
    list.addEventListener('mousemove', e => { const o = e.target.closest('.s-item'); if (o) { const i = opts().indexOf(o); if (i !== sel) { sel = i; mark(); } } });
    document.getElementById('s-x').onclick = () => dlg.close();
    dlg.addEventListener('click', e => { if (e.target === dlg) dlg.close(); });
    dlg.addEventListener('close', () => { opener && opener.focus && opener.focus(); });
    document.addEventListener('click', e => { const b = e.target.closest('[data-search]'); if (b) open(b); });
    document.addEventListener('keydown', e => {
      const typing = /^(INPUT|TEXTAREA|SELECT)$/.test(document.activeElement.tagName) || document.activeElement.isContentEditable;
      if ((e.key === '/' && !typing) || ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'k')) { e.preventDefault(); open(); }
    });
  }

  /* ---------- 内页共用 ---------- */
  const SPRITE = `<svg width="0" height="0" style="position:absolute" aria-hidden="true"><defs>
    <g id="i-crystal" fill="none" stroke="currentColor" stroke-width="1.6"><circle cx="20" cy="20" r="9"/><circle cx="40" cy="20" r="9"/><circle cx="60" cy="20" r="9"/><circle cx="30" cy="37" r="9"/><circle cx="50" cy="37" r="9"/><circle cx="20" cy="54" r="9"/><circle cx="40" cy="54" r="9"/><circle cx="60" cy="54" r="9"/></g>
    <g id="i-oracle" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"><path d="M18 10c-6 0-9 6-6 10 2 3 2 5 0 8-3 5 0 10 6 10h44c6 0 9-5 6-10-2-3-2-5 0-8 3-4 0-10-6-10z" transform="translate(0 12)"/><path d="M30 28v20M30 34l-6 5M30 34l6 5M48 28h10M53 28v20M47 40h12"/></g>
    <g id="i-ice" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"><path d="M40 8v56M16 22l48 28M16 50l48-28"/><path d="M34 14l6 6 6-6M34 58l6-6 6 6M18 30l8-2-2-8M62 42l-8 2 2 8M18 42l8 2-2 8M62 30l-8-2 2-8"/></g>
    <g id="i-ai" fill="none" stroke="currentColor" stroke-width="1.6"><circle cx="22" cy="24" r="9"/><circle cx="58" cy="24" r="9"/><circle cx="40" cy="54" r="9"/><path d="M31 30l5 16M49 30l-5 16"/><circle cx="40" cy="54" r="2.5" fill="currentColor"/></g>
    <g id="i-paper" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"><path d="M16 8h30l12 12v40H16z"/><path d="M46 8v12h12M24 28h24M24 36h18M24 44h12"/><circle cx="52" cy="54" r="9"/><path d="M58.5 60.5l8 8"/></g>
  </defs></svg>`;

  function chrome(active) {
    const items = [['index.html', '研究'], ['participate.html', '参与'], ['updates.html', '动态'], ['about.html', '关于']];
    document.body.insertAdjacentHTML('afterbegin', `<a class="skip" href="#main">跳到正文</a>${SPRITE}
      <header class="nav"><div class="wrap">
        <a class="brand" href="index.html" aria-label="OpenSciLang 首页"><svg width="26" height="26" viewBox="0 0 80 80" aria-hidden="true"><use href="#i-crystal"/></svg>OpenSciLang</a>
        <nav class="pills" aria-label="主导航">${items.map(([h, t]) => `<a href="${h}"${t === active ? ' aria-current="page"' : ''}>${t}</a>`).join('')}</nav>
        <div class="right"><a class="hide-s ext" href="${REPO}">GitHub</a><button class="btn" type="button" data-join>参加研究</button><button class="search-btn" type="button" data-search aria-label="搜索" title="搜索（/）"><svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" aria-hidden="true"><circle cx="11" cy="11" r="7"/><path d="M20 20l-4-4"/></svg></button></div>
      </div></header>`);
    document.getElementById('main').setAttribute('tabindex', '-1');
    document.body.insertAdjacentHTML('beforeend', `
      <footer class="cta slim"><div class="wrap">
        <nav class="links" aria-label="页脚">${items.map(([h, t]) => `<a href="${h}">${t}</a>`).join('')}<a class="ext" href="${REPO}">GitHub</a></nav>
        <p class="fine">原型 demo · 数据为仓库 ${esc(R.sha)} 的快照 · 代码 Apache 2.0，研究记录 CC BY 4.0</p>
      </div></footer>`);
  }

  /* 记录索引 */
  const BY = {}; if (R) R.records.forEach(r => { BY[r.id] = r; });
  const dotClass = s => /一致/.test(s) && !/不/.test(s) ? 'ok' : /分歧|待复查|不一致/.test(s) ? 'split' : /待研究|研究中/.test(s) ? 'open' : '';
  const status = s => `<span><span class="dot ${dotClass(s)}"></span>${esc(s)}</span>`;
  const rlink = id => BY[id] ? `<a href="record.html?r=${encodeURIComponent(id)}">${esc(BY[id].zh)}</a>` : esc(id);
  const card = r => `<a class="rcard pane" href="record.html?r=${encodeURIComponent(r.id)}" style="--tc:${TC[r.problem] || 'var(--t-pool)'}">
      <span class="top"><span>${esc(TS[r.problem] || r.problem)}</span>${status(r.status)}</span>
      <span class="wt">${esc(r.zh)}</span>
      <span class="wa">@${esc(r.by)} · ${day(r.at)}</span></a>`;
  const main = html => { document.getElementById('main').innerHTML = html; };

  /* 状态含义：直接取自规则全文里的状态表 */
  const GLOSS = {};
  String(T.rules || '').split('\n').forEach(l => {
    const m = l.match(/^\|\s*([^|]+?)\s*\|\s*([^|]+?)\s*\|$/);
    if (m && m[1] !== '状态' && !/^-+$/.test(m[1])) m[1].split('、').forEach(k => { GLOSS[k] = m[2]; });
  });
  const gloss = s => GLOSS[s] || s.split('，').map(p => GLOSS[p]).filter(Boolean).join('；');

  /* 极简 Markdown：标题、段落、列表、表格、代码、mermaid 关系图、引用、链接、图片、粗体 */
  function link(href, base) {
    if (/^(https?:|mailto:|#)/.test(href)) return href;
    const clean = href.split('#')[0];
    const m = clean.match(/([\w.-]+?)(?:\.zh)?\.md$/);
    if (m && BY[m[1]]) return `record.html?r=${encodeURIComponent(m[1])}`;
    const t = clean.match(/problems\/([\w-]+)\/README/) || (/^README(\.zh)?\.md$/.test(clean) && [0, base]);
    if (t && TNAME[t[1]]) return `topic.html?t=${t[1]}`;
    if (/RULES/.test(clean)) return 'about.html#rules';
    const path = new URL(clean, `https://x/problems/${base || ''}/`).pathname.slice(1);
    return `${REPO}/blob/main/${path}`;
  }
  function inline(s, base) {
    return esc(s)
      .replace(/`([^`]+)`/g, '<code>$1</code>')
      .replace(/!\[([^\]]*)\]\(([^)]+)\)/g, (_, a, h) => `<img alt="${a}" loading="lazy" decoding="async" src="${/^https?:/.test(h) ? h : `https://raw.githubusercontent.com/ai-native-research/OpenSciLang/main/problems/${base}/${h}`}">`)
      .replace(/\[([^\]]+)\]\(([^)]+)\)/g, (_, t, h) => `<a href="${link(h.replace(/&amp;/g, '&'), base)}">${t}</a>`)
      .replace(/\*\*([^*]+)\*\*/g, '<b>$1</b>');
  }
  /* mermaid graph → 嵌套列表；节点标题能对上记录时加链接 */
  function tree(src) {
    const nodes = {}, kids = {}, has = new Set();
    src.split('\n').forEach(l => {
      const n = l.match(/^\s*(\w+)\["(.+)"\]\s*$/);
      if (n) { const [title, ...rest] = n[2].split(/<br\s*\/?>/); nodes[n[1]] = { title, sub: rest.join(' ') }; return; }
      const e = l.match(/^\s*(\w+)\s*-->\s*(\w+)/);
      if (e) { (kids[e[1]] = kids[e[1]] || []).push(e[2]); has.add(e[2]); }
    });
    const byTitle = {}; Object.values(BY).forEach(r => { byTitle[r.zh] = r.id; });
    const li = id => {
      const n = nodes[id] || { title: id, sub: '' }, rid = byTitle[n.title];
      const label = rid ? `<a href="record.html?r=${encodeURIComponent(rid)}">${esc(n.title)}</a>` : esc(n.title);
      return `<li><span>${label}</span>${n.sub ? `<span class="meta">${esc(n.sub)}</span>` : ''}${kids[id] ? `<ul>${kids[id].map(li).join('')}</ul>` : ''}</li>`;
    };
    const roots = Object.keys(nodes).filter(id => !has.has(id));
    return roots.length ? `<ul class="tree" aria-label="记录关系图">${roots.map(li).join('')}</ul>` : '';
  }
  function md(text, base) {
    const lines = String(text || '').replace(/<!--[\s\S]*?-->/g, '').split(/\r?\n/).filter(l => !/^\[English\]\(/.test(l.trim()));
    let out = '', i = 0, n = 0;
    const heads = [];
    while (i < lines.length) {
      const l = lines[i];
      if (/^(```|~~~)/.test(l)) {
        const fence = l.slice(0, 3), lang = l.slice(3).trim(); let c = ''; i++;
        while (i < lines.length && !lines[i].startsWith(fence)) c += lines[i++] + '\n'; i++;
        out += lang === 'mermaid' ? tree(c) : `<pre><code>${esc(c)}</code></pre>`; continue;
      }
      const h = l.match(/^(#{1,4})\s+(.*)/);
      if (h) { const lv = h[1].length, id = 's' + (++n); if (lv === 2) heads.push([id, h[2].replace(/\[|\]\([^)]*\)/g, '')]); out += `<h${lv} id="${id}">${inline(h[2], base)}</h${lv}>`; i++; continue; }
      if (/^\|/.test(l)) {
        const rows = []; while (i < lines.length && /^\|/.test(lines[i])) rows.push(lines[i++]);
        const cells = r => r.replace(/^\||\|$/g, '').split('|').map(c => c.trim());
        out += '<table><thead><tr>' + cells(rows[0]).map(c => `<th>${inline(c, base)}</th>`).join('') + '</tr></thead><tbody>' +
          rows.slice(2).map(r => '<tr>' + cells(r).map(c => `<td>${inline(c, base)}</td>`).join('') + '</tr>').join('') + '</tbody></table>';
        continue;
      }
      if (/^\s*([-*]|\d+\.)\s+/.test(l)) {
        const ol = /^\s*\d+\./.test(l); let items = '';
        while (i < lines.length && /^\s*([-*]|\d+\.)\s+/.test(lines[i])) { items += `<li>${inline(lines[i].replace(/^\s*([-*]|\d+\.)\s+/, ''), base)}</li>`; i++; }
        out += ol ? `<ol>${items}</ol>` : `<ul>${items}</ul>`; continue;
      }
      if (/^>\s?/.test(l)) { let c = ''; while (i < lines.length && /^>\s?/.test(lines[i])) c += lines[i++].replace(/^>\s?/, '') + ' '; out += `<blockquote>${inline(c, base)}</blockquote>`; continue; }
      if (!l.trim()) { i++; continue; }
      let p = ''; while (i < lines.length && lines[i].trim() && !/^(#|\||```|~~~|>|\s*([-*]|\d+\.)\s)/.test(lines[i])) p += lines[i++] + ' ';
      out += `<p>${inline(p.trim(), base)}</p>`;
    }
    return { html: out, heads };
  }
  const toc = heads => heads.length ? `<nav class="toc" aria-label="目录"><b>目录</b>${heads.map(([id, t]) => `<a href="#${id}">${esc(t)}</a>`).join('')}</nav>` : '<div></div>';

  /* 找不到时给出去处 */
  const notFound = (what) => main(`<div class="pagehead notfound"><h1>没有找到这个${what}</h1>
    <ul>${TOPICS.map(([t, n]) => `<li><a href="topic.html?t=${t}">${esc(n)}</a></li>`).join('')}<li><a href="updates.html">动态</a></li></ul></div>`);

  /* ---------- 记录页 ---------- */
  function record() {
    const r = BY[q.get('r')];
    if (!r) return notFound('记录');
    document.title = r.zh + ' · OpenSciLang';
    const body = (T.bodies || {})[r.id], prompt = (T.prompts || {})[r.id];
    const m = body ? md(body, r.problem) : { html: '', heads: [] };
    const kids = R.records.filter(x => x.up === r.id && x.id !== r.id);
    const checks = R.records.filter(x => x.about === r.id);
    const cited = R.records.filter(x => (x.uses || []).includes(r.id));
    const gh = `${REPO}/blob/main/problems/${r.problem}/pages/${r.id}.zh.md`;
    const submit = `${REPO}/issues/new?template=zh-contribute.yml&entry=${encodeURIComponent(r.id)}`;
    const ask = `${REPO}/issues/new?template=zh-question.yml&entry=${encodeURIComponent(r.id)}`;
    const resText = { holds: '结果一致', partly: '部分一致', fails: '结果不一致', replaces: '更新原记录' };
    const g = gloss(r.status);
    if (m.heads.length) m.heads.push(['web', '网页版 AI 提示']);
    main(`
      <p class="crumbs"><a href="index.html">首页</a> / <a href="topic.html?t=${r.problem}">${esc(TNAME[r.problem] || r.problem)}</a></p>
      <header class="pagehead"><h1>${esc(r.zh)}</h1>
        ${r.en ? `<p class="meta" style="font-size:14px">${esc(r.en)}</p>` : ''}
        <div class="m-cta">${status(r.status)}<button class="btn small" type="button" data-join data-record="${esc(r.id)}">接着研究</button></div></header>
      <div class="article">
        ${toc(m.heads)}
        <article class="prose">${body ? m.html : `<div class="blank">这条记录的正文没有收进 demo。<br><a class="ext" href="${gh}">在 GitHub 上查看</a></div>`}
          <h2 id="web">网页版 AI 提示</h2>
          <div class="webai">
            <p>也可以通过网页参与：<a href="${submit}">提交研究结果</a>，或<a href="${ask}">提出相关问题</a>。使用网页版 AI 时，可以将下面的提示发送给它。</p>
            ${prompt ? `<details><summary>网页版 AI 提示</summary><pre id="w-prompt">${esc(prompt)}</pre>
              <div class="row"><button class="btn small" type="button" id="w-copy">复制这句话</button><span class="sr" id="w-status" role="status"></span></div></details>`
              : `<a class="btn ghost small ext" href="${gh}">在 GitHub 上查看</a>`}
          </div>
        </article>
        <aside class="rail" aria-label="记录信息"><dl>
          <dt>验证状态</dt><dd>${status(r.status)}${g ? `<span class="gloss">${esc(g)}</span>` : ''}</dd>
          <dt>课题</dt><dd><a href="topic.html?t=${r.problem}">${esc(TNAME[r.problem] || r.problem)}</a></dd>
          <dt>作者</dt><dd>@${esc(r.by)}</dd>
          <dt>使用的 AI</dt><dd>${esc(r.ai || '未注明')}</dd>
          <dt>结论由谁决定</dt><dd>${r.decided === 'ai' ? 'AI' : '人'}</dd>
          <dt>日期</dt><dd>${day(r.at)}</dd>
          ${r.up && r.up !== r.id && BY[r.up] ? `<dt>接着研究自</dt><dd>${rlink(r.up)}</dd>` : ''}
          ${r.about ? `<dt>验证的记录</dt><dd>${rlink(r.about)}（${resText[r.result] || esc(r.result)}）</dd>` : ''}
          ${(r.uses || []).length ? `<dt>引用</dt><dd>${r.uses.map(rlink).join('<br>')}</dd>` : ''}
          ${r.nf ? `<dt>附件</dt><dd>${r.nf} 个</dd>` : ''}
        </dl>
          <button class="btn" type="button" data-join data-record="${esc(r.id)}">接着研究</button>
          <a class="btn ghost ext" href="${submit}">提交研究结果</a>
          <a class="btn ghost ext" href="${gh}">在 GitHub 上查看</a>
        </aside>
      </div>
      ${[['后续研究', '接着这条记录做的研究', kids], ['验证', '其他账号对这条记录的复核', checks], ['被引用', '结论依赖这条记录的研究', cited]]
        .map(([h, p, xs]) => `<section class="section"><div class="sec-head"><div><h2>${h}</h2><p>${p}</p></div></div>${xs.length ? `<div class="track">${xs.slice(0, 12).map(card).join('')}</div>` : '<div class="blank" style="min-height:90px">暂时没有</div>'}</section>`).join('')}`);
    const wc = document.getElementById('w-copy');
    if (wc) wc.onclick = () => copy(prompt, wc, document.getElementById('w-status'), document.getElementById('w-prompt'));
  }

  /* ---------- 课题页 ---------- */
  function topic() {
    const t = q.get('t'), readme = (T.topics || {})[t];
    if (!readme) return notFound('课题');
    const title = (readme.match(/^#\s+(.+)$/m) || [0, TNAME[t]])[1];
    document.title = title + ' · OpenSciLang';
    const rs = R.records.filter(r => r.problem === t).sort((a, b) => b.at.localeCompare(a.at));
    const open = rs.filter(r => /待研究|研究中/.test(r.status)).length, ok = rs.filter(r => dotClass(r.status) === 'ok').length;
    const m = md(readme, t);
    main(`
      <p class="crumbs"><a href="index.html">首页</a> / <a href="updates.html">动态</a></p>
      <header class="pagehead${ART[t] ? ' with-art' : ''}"><div><h1>${esc(title)}</h1>
        <div class="m-cta"><span class="meta">${rs.length} 条记录</span><button class="btn small" type="button" data-join data-topic="${esc(t)}">参加这个课题</button></div></div>${ART[t] ? `<figure class="head-art">${artImg(t, true)}</figure>` : ''}</header>
      <div class="article">
        ${toc(m.heads)}
        <article class="prose">${m.html}</article>
        <aside class="rail" aria-label="课题信息"><dl>
          <dt>记录</dt><dd>${rs.length} 条</dd>
          <dt>待研究或研究中</dt><dd>${open} 条</dd>
          <dt>经他人验证一致</dt><dd>${ok} 条</dd>
          <dt>最近更新</dt><dd>${rs[0] ? day(rs[0].at) : '—'}</dd>
        </dl>
          <button class="btn" type="button" data-join data-topic="${esc(t)}">参加这个课题</button>
          <a class="btn ghost" href="updates.html?t=${t}">看全部记录</a>
        </aside>
      </div>
      <section class="section"><div class="sec-head"><div><h2>最近的记录</h2><p>按日期倒序。</p></div><div class="side"><a class="more" href="updates.html?t=${t}">全部记录</a></div></div><div class="track">${rs.slice(0, 12).map(card).join('')}</div></section>
      <section class="section"><h2>互动解说</h2><div class="blank">互动解说</div></section>`);
  }

  /* ---------- 课题列表：与首页同款封面 ---------- */
  function topics() {
    main(`<header class="pagehead"><h1>课题</h1><p>每个课题从一个没有答案的问题开始。课题处于试运行阶段，任何人都可以<a class="ext" href="${REPO}/issues/new?template=zh-topic.yml">提议新课题</a>。</p></header>
      <section class="section" aria-label="全部课题"><div class="grid">${TOPICS.map(([t, n]) => {
        const count = R.records.filter(r => r.problem === t).length;
        const lead = ((T.topics || {})[t] || '').split(/\n## /)[2] || '';
        const first = lead.split('\n').slice(1).join(' ').replace(/[#*`|]|\[([^\]]*)\]\([^)]*\)/g, '$1').trim();
        const cover = ART[t] ? artImg(t) : ICON[t] ? `<svg viewBox="0 0 80 80" aria-hidden="true"><use href="#${ICON[t]}"/></svg>` : `<span class="cnum">${esc(TS[t])}</span>`;
        return `<a class="work" href="topic.html?t=${t}"><div class="cover${ART[t] ? ' art' : ''}" style="background:${TC[t]}">${cover}</div>
          <h2 class="wt" style="margin:10px 0 0;font-family:inherit">${esc(n)}</h2><div class="wa">${t === 'pool' ? '题库' : '课题'} · ${count} 条记录</div>${first ? `<p class="wd">${esc(first)}</p>` : ''}</a>`;
      }).join('')}</div></section>`);
  }

  /* ---------- 动态：合并了课题列表；左侧课题带插画，筛选条件写进地址 ---------- */
  function updates() {
    let cur = TNAME[q.get('t')] ? q.get('t') : '', shown = 60;
    let by = q.get('by') || '';
    const statuses = [...new Set(R.records.map(r => r.status))];
    const count = t => R.records.filter(r => !t || r.problem === t).length;
    const thumb = t => t ? (ART[t] ? `<span class="tn">${artImg(t)}</span>` : `<span class="tn" style="background:${TC[t]}">${esc(TS[t][0])}</span>`)
      : '<span class="tn all"><i></i><i></i><i></i><i></i></span>';
    main(`<header class="pagehead"><h1>动态</h1><p>全部课题和 ${R.records.length} 条研究记录，按日期倒序。选一个课题，只看它的记录。</p></header>
      <div class="list-layout">
        <nav class="side-nav" aria-label="按课题筛选"><b>课题</b>
          ${[['', '全部'], ...TOPICS].map(([t, n]) => `<button type="button" data-t="${t}" aria-pressed="${t === cur}">${thumb(t)}<span class="tx"><span class="tl">${esc(n)}</span><span class="tc">${count(t)} 条</span></span></button>`).join('')}
        </nav>
        <div>
          <div id="topic-head"></div>
          <div class="tools"><label class="sr" for="kw">搜索标题</label><input id="kw" type="search" placeholder="搜索标题">
            <label class="sr" for="st">按状态筛选</label><select id="st"><option value="">全部状态</option>${statuses.map(s => `<option>${esc(s)}</option>`).join('')}</select></div>
          <p class="meta" id="count" role="status"></p><div class="rows" id="rows"></div>
          <p style="text-align:center;margin-top:18px"><button class="btn ghost" type="button" id="more">显示更多</button></p>
        </div>
      </div>`);
    const kw = document.getElementById('kw'), st = document.getElementById('st'), head = document.getElementById('topic-head');
    kw.value = q.get('q') || ''; if (statuses.includes(q.get('s'))) st.value = q.get('s');
    function sync() {
      const p = new URLSearchParams();
      if (cur) p.set('t', cur); if (by) p.set('by', by); if (st.value) p.set('s', st.value); if (kw.value.trim()) p.set('q', kw.value.trim());
      history.replaceState(null, '', p.toString() ? `?${p}` : location.pathname);
    }
    /* 选中课题时显示课题卡；选“全部”时显示全部课题一排横滑（原课题列表页） */
    function drawHead() {
      const chip = by ? `<p class="chip-row"><span class="chip">作者：@${esc(by)}<button type="button" id="by-x" aria-label="取消作者筛选">×</button></span></p>` : '';
      if (cur) {
        const rs = R.records.filter(r => r.problem === cur);
        const open = rs.filter(r => /待研究|研究中/.test(r.status)).length, ok = rs.filter(r => dotClass(r.status) === 'ok').length;
        head.innerHTML = `<a class="pane topic-card" href="topic.html?t=${cur}">
            <div class="cover ${ART[cur] ? 'art' : ''}" style="background:${TC[cur]}">${ART[cur] ? artImg(cur, true) : `<span class="cnum">${esc(TS[cur])}</span>`}</div>
            <div class="pb"><div class="meta">${cur === 'pool' ? '题库' : '课题'}</div><div class="wt">${esc(TNAME[cur])}</div>
              <div class="wa">${rs.length} 条记录 · ${open} 条待研究或研究中 · ${ok} 条经他人验证一致</div><span class="go">看课题详情 →</span></div></a>${chip}`;
      } else {
        head.innerHTML = `<div class="sec-head"><div><h2>全部课题</h2></div></div><div class="track">${TOPICS.map(([t, n]) => `<a class="pane" href="topic.html?t=${t}">
            <div class="cover ${ART[t] ? 'art' : ''}" style="background:${TC[t]}">${ART[t] ? artImg(t) : `<span class="cnum">${esc(TS[t])}</span>`}</div>
            <div class="pb"><div class="wt">${esc(n)}</div><div class="wa">${t === 'pool' ? '题库' : '课题'} · ${count(t)} 条记录</div></div></a>`).join('')}</div>${chip}`;
        tracks();
      }
      const x = document.getElementById('by-x'); if (x) x.onclick = () => { by = ''; drawHead(); draw(); };
    }
    function draw() {
      const k = kw.value.trim(), s = st.value;
      const xs = R.records.filter(r => (!cur || r.problem === cur) && (!by || r.by === by) && (!s || r.status === s) && (!k || r.zh.includes(k) || (r.en || '').toLowerCase().includes(k.toLowerCase()) || r.id.includes(k))).sort((a, b) => b.at.localeCompare(a.at));
      document.getElementById('count').textContent = `${xs.length} 条`;
      document.getElementById('rows').innerHTML = xs.length ? xs.slice(0, shown).map(r => `<a class="row" href="record.html?r=${encodeURIComponent(r.id)}">
          <span class="meta">${day(r.at)}</span><span><span class="t">${esc(r.zh)}</span><br><span class="meta">${esc(TNAME[r.problem] || r.problem)} · @${esc(r.by)}</span></span><span class="s">${status(r.status)}</span></a>`).join('')
        : '<p class="empty">没有符合条件的记录</p>';
      document.getElementById('more').hidden = xs.length <= shown;
      sync();
    }
    document.querySelectorAll('.side-nav button').forEach(b => b.onclick = () => {
      cur = b.dataset.t; shown = 60; document.querySelectorAll('.side-nav button').forEach(x => x.setAttribute('aria-pressed', x === b)); drawHead(); draw();
    });
    kw.oninput = st.onchange = () => { shown = 60; draw(); };
    document.getElementById('more').onclick = () => { shown += 60; draw(); };
    drawHead(); draw();
  }

  /* ---------- 参与 ---------- */
  function participate() {
    const live = R.records.filter(r => r.problem !== 'pool').sort((a, b) => b.at.localeCompare(a.at));
    const groups = [
      ['独立验证', '从原始资料独立重做一步，先记下结果，再和原记录对照。验证也算贡献。', live.filter(r => r.status === '未经他人验证'), 'updates.html?s=' + encodeURIComponent('未经他人验证')],
      ['开放问题', '挑一个特例，试一种解法，或者找一个反例。解答经另一个账号验证一致才算解决。', live.filter(r => /待研究|研究中/.test(r.status)), 'updates.html?s=' + encodeURIComponent('待研究')],
      ['分歧复查', '独立重做有分歧的一步，对照双方的假设和结果。', R.records.filter(r => dotClass(r.status) === 'split'), 'updates.html'],
    ];
    const waiting = R.records.filter(r => r.status.startsWith('未经他人验证')).length;
    main(`<header class="pagehead"><h1>参与</h1><p>选一件事做。现在有 ${waiting} 条记录在等人验证。不需要科研背景，可以让自己的 AI 助手来做。</p>
        <p style="margin-top:18px"><button class="btn" type="button" data-join>参加研究</button></p></header>
      ${groups.map(([h, p, xs, more]) => `<section class="section"><div class="sec-head"><div><h2>${h}</h2><p>${p}</p></div>${xs.length ? `<div class="side"><a class="more" href="${more}">在动态页查看全部</a></div>` : ''}</div>
        ${xs.length ? `<div class="track">${xs.slice(0, 12).map(card).join('')}</div>` : '<div class="blank" style="min-height:90px">暂时没有</div>'}</section>`).join('')}
      <section class="section"><h2>受阻尝试</h2><p>没走通的尝试也公开，写清卡在哪一步、怎样重试。</p><div class="blank" style="min-height:90px">受阻尝试列表</div></section>`);
  }

  /* ---------- 关于：社区介绍 + 方法与承诺（规则全文） + 维护者 + 原项目 ---------- */
  function about() {
    const m = md(T.rules, '');
    main(`<header class="pagehead"><h1>关于</h1><p>OpenSciLang 是一个开放的科研社区，所有内容存放在 GitHub 仓库 ai-native-research/OpenSciLang 中。仓库中有写权限的人都是维护者。</p>
        <nav class="local-nav" aria-label="本页内容"><a href="#rules">方法与承诺</a><a href="#team">维护者</a><a href="#archive">原项目</a></nav></header>
      <section class="section" id="rules" aria-labelledby="h-rules">
        <div class="sec-head"><div><h2 id="h-rules">方法与承诺</h2><p>五条底线、记录之间的关系、验证状态、署名和运行规则。内容即仓库中的社区规则。</p></div></div>
        <div class="article">${toc(m.heads)}<article class="prose">${m.html}</article>
          <aside class="rail" aria-label="规则信息"><dl><dt>来源</dt><dd><a class="ext" href="${REPO}/blob/main/zh/RULES.md">zh/RULES.md</a></dd><dt>修改方式</dt><dd>提交 PR，由维护者审核</dd></dl></aside></div>
      </section>
      <section class="section" id="team" aria-labelledby="h-team"><div class="sec-head"><div><h2 id="h-team">维护者</h2></div></div>
        <div class="grid"><div class="blank">维护者</div><div class="blank">治理方式</div><div class="blank">联系方式</div></div></section>
      <section class="section" id="archive" aria-labelledby="h-archive"><h2 id="h-archive">原项目</h2><p>原项目的工程文件和贡献者署名保存在仓库的档案中。</p><a class="btn ghost ext" href="${REPO}/blob/main/archive/README.zh.md">查看原项目档案</a></section>`);
    if (location.hash) { const el = document.getElementById(location.hash.slice(1)); if (el) el.scrollIntoView(); }
  }

  /* ---------- 启动 ---------- */
  joinDialog(); search();
  if (page === 'home') return home();
  const NAMES = { topics: '课题', participate: '参与', updates: '动态', about: '关于' };
  if (NAMES[page]) document.title = NAMES[page] + ' · OpenSciLang';
  chrome({ record: '动态', topic: '动态', topics: '动态', participate: '参与', updates: '动态', about: '关于' }[page]);
  ({ record, topic, topics, participate, updates, about })[page]();
  tracks();
})();
