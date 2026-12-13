(function(){
  const $ = id => document.getElementById(id);

  // Региональные коэффициенты рекалибровки SCORE2 / SCORE2-OP (ESC 2021 / 2025)
  const CAL = {
    low:      { m40:[-0.5699,0.7476], f40:[-0.7380,0.7019], m70:[-0.09,0.95], f70:[-0.08,0.94] },
    moderate: { m40:[-0.1565,0.8009], f40:[-0.3143,0.7701], m70:[ 0.08,0.98], f70:[ 0.12,0.97] },
    high:     { m40:[ 0.3207,0.9360], f40:[ 0.5710,0.9369], m70:[ 0.32,1.02], f70:[ 0.38,1.01] },
    veryhigh: { m40:[ 0.5836,0.8294], f40:[ 0.9412,0.8329], m70:[ 0.58,1.05], f70:[ 0.65,1.04] }
  };

  function calcSCORE2(age, sex, smk, sbp, tc, hdl, reg) {
    const c_age = (age - 60) / 5;
    const c_sbp = (sbp - 120) / 20;
    const c_tc  = (tc - 6) / 1;
    const c_hdl = (hdl - 1.3) / 0.5;
    const cal = CAL[reg] || CAL.veryhigh;

    if (age < 70) {
      let lp, s0, sc;
      if (sex === 'm') {
        lp = 0.3742*c_age + 0.6012*smk + 0.2777*c_sbp + 0.1458*c_tc - 0.2698*c_hdl
           - 0.0755*c_age*smk - 0.0255*c_age*c_sbp - 0.0281*c_age*c_tc + 0.0426*c_age*c_hdl;
        s0 = 0.9605; sc = cal.m40;
      } else {
        lp = 0.4648*c_age + 0.7744*smk + 0.3131*c_sbp + 0.1002*c_tc - 0.2606*c_hdl
           - 0.1088*c_age*smk - 0.0277*c_age*c_sbp - 0.0226*c_age*c_tc + 0.0613*c_age*c_hdl;
        s0 = 0.9776; sc = cal.f40;
      }
      const raw = 1 - Math.pow(s0, Math.exp(lp));
      const clp = Math.min(Math.max(raw, 1e-6), 1 - 1e-6);
      const z = Math.log(-Math.log(1 - clp));
      return (1 - Math.exp(-Math.exp(sc[0] + sc[1] * z))) * 100;
    } else {
      const a70 = (age - 73) / 5;
      let lp, s0, sc;
      if (sex === 'm') {
        lp = 0.0634*a70 + 0.3524*smk + 0.0094*(sbp-150) + 0.0850*(tc-6) - 0.3564*(hdl-1.4)
           - 0.0247*a70*smk - 0.0005*a70*(sbp-150) + 0.0073*a70*(tc-6) + 0.0091*a70*(hdl-1.4);
        s0 = 0.7576; sc = cal.m70;
      } else {
        lp = 0.0789*a70 + 0.4921*smk + 0.0102*(sbp-150) + 0.0605*(tc-6) - 0.3040*(hdl-1.4)
           - 0.0255*a70*smk - 0.0004*a70*(sbp-150) - 0.0009*a70*(tc-6) + 0.0154*a70*(hdl-1.4);
        s0 = 0.8082; sc = cal.f70;
      }
      const raw = 1 - Math.pow(s0, Math.exp(lp));
      const clp = Math.min(Math.max(raw, 1e-6), 1 - 1e-6);
      const z = Math.log(-Math.log(1 - clp));
      return (1 - Math.exp(-Math.exp(sc[0] + sc[1] * z))) * 100;
    }
  }

  // ACC/AHA Pooled Cohort Equations (ASCVD) для возраста 20-39 лет (расчет 10-летнего и пожизненного риска)
  function calcASCVD2039(age, sex, smk, sbp, bpMeds, tc, hdl, dm) {
    const lnAge = Math.log(Math.max(age, 20));
    const lnTC  = Math.log(Math.max(tc * 38.67, 80));
    const lnHDL = Math.log(Math.max(hdl * 38.67, 15));
    const lnSBP = Math.log(Math.max(sbp, 80));
    let sum, mean, s0;
    if (sex === 'm') {
      sum = 12.344*lnAge + 11.853*lnTC - 2.664*lnAge*lnTC - 7.990*lnHDL + 1.769*lnAge*lnHDL
          + (bpMeds ? 1.797*lnSBP : 1.764*lnSBP) + 7.837*smk - 1.795*lnAge*smk + 0.658*dm;
      mean = 61.18; s0 = 0.9144;
    } else {
      sum = -29.799*lnAge + 4.884*lnAge*lnAge + 13.540*lnTC - 3.114*lnAge*lnTC - 13.578*lnHDL
          + 3.149*lnAge*lnHDL + (bpMeds ? 2.019*lnSBP : 1.957*lnSBP) + 7.574*smk - 1.665*lnAge*smk + 0.661*dm;
      mean = -29.18; s0 = 0.9665;
    }
    const r10 = (1 - Math.pow(s0, Math.exp(sum - mean))) * 100;
    // Пожизненный риск ASCVD (Lloyd-Jones / ACC/AHA)
    let maj = 0;
    if (tc >= 6.2) maj += 2; else if (tc >= 5.2) maj += 1;
    if (sbp >= 160 || bpMeds) maj += 2; else if (sbp >= 140) maj += 1;
    if (smk) maj += 2;
    if (dm) maj += 2;
    let life = sex === 'm' ? 5 : 8;
    if (maj >= 4) life = sex === 'm' ? 69 : 50;
    else if (maj >= 2) life = sex === 'm' ? 50 : 39;
    else if (maj === 1) life = sex === 'm' ? 36 : 27;
    else if (tc >= 4.7 || sbp >= 120) life = sex === 'm' ? 25 : 20;
    return { r10: Math.max(0.1, r10), life };
  }

  function calcEGFR(cr, age, sex) {
    if (!cr || cr <= 0) return null;
    const scr = cr / 88.4;
    const k = sex === 'f' ? 0.7 : 0.9;
    const a = sex === 'f' ? -0.241 : -0.302;
    const f = sex === 'f' ? 1.012 : 1.0;
    return 142 * Math.pow(Math.min(scr/k, 1), a) * Math.pow(Math.max(scr/k, 1), -1.2) * Math.pow(0.9938, age) * f;
  }

  function calcRiskAge(pct, sex, reg) {
    if (pct === null || isNaN(pct)) return null;
    for (let a = 40; a <= 89; a++) {
      if (calcSCORE2(a, sex, 0, 120, 4.5, 1.4, reg) >= pct) return a;
    }
    return 89;
  }

  function update() {
    const age = parseFloat($('age').value) || 50;
    const sex = $('sex').value;
    const reg = $('reg').value;
    const smk = $('smk').checked ? 1 : 0;
    const bpMeds = $('bp_meds').checked;
    const sbp = parseFloat($('sbp').value) || 120;
    const dbp = parseFloat($('dbp').value) || 80;
    const hr  = parseFloat($('hr').value) || 70;
    const tc  = parseFloat($('tc').value) || 4.5;
    const hdl = parseFloat($('hdl').value) || 1.3;
    const tg  = parseFloat($('tg').value) || 1.2;
    const ldlIn = parseFloat($('ldl').value);
    const cr  = parseFloat($('cr').value);
    const ua  = parseFloat($('ua').value);
    const h   = parseFloat($('h').value);
    const w   = parseFloat($('w').value);

    // Расчет ХС-ЛНП (Фридвальд при ТГ <= 4.5)
    let ldl = !isNaN(ldlIn) && ldlIn > 0 ? ldlIn : (tg <= 4.5 ? Math.max(0.5, tc - hdl - tg/2.2) : null);
    const nonHdl = Math.max(0.5, tc - hdl);

    // ИМТ и СКФ
    const bmi = (h > 0 && w > 0) ? w / Math.pow(h / 100, 2) : null;
    const egfr = calcEGFR(cr, age, sex);
    const pp = sbp - dbp;

    let badges = [];
    if (bmi) {
      let bTxt = bmi < 25 ? 'Норма' : (bmi < 30 ? 'Избыток' : 'Ожирение');
      badges.push(`<span class="b-pill ${bmi>=30?'warn':''}">ИМТ: ${bmi.toFixed(1)} кг/м² (${bTxt})</span>`);
    }
    if (egfr) {
      let gCls = egfr < 30 ? 'crit' : (egfr < 60 ? 'warn' : '');
      badges.push(`<span class="b-pill ${gCls}">СКФ (CKD-EPI): ${Math.round(egfr)} мл/мин</span>`);
    }
    if (ldl !== null && (isNaN(ldlIn) || ldlIn <= 0)) {
      badges.push(`<span class="b-pill">Расч. ХС-ЛНП: ${ldl.toFixed(2)} ммоль/л</span>`);
    }
    badges.push(`<span class="b-pill">не-ЛПВП: ${nonHdl.toFixed(2)} ммоль/л</span>`);
    if (pp >= 60) badges.push(`<span class="b-pill warn">Пульсовое АД: ${pp} мм рт.ст.</span>`);
    $('badges').innerHTML = badges.join('');

    // Автоактивация ХБП ТОЛЬКО при низком СКФ (< 60), без ложного срабатывания галочки при нормальном СКФ
    const ckdChk = $('c_ckd');
    const ckdTag = $('tag_ckd');
    const ckdRow = $('row_ckd');
    if (egfr !== null && egfr < 60) {
      ckdChk.checked = true;
      ckdRow.classList.add('auto-active');
      if (egfr < 30) {
        ckdTag.textContent = `ХБП С4–5 (СКФ ${Math.round(egfr)}): Оч. высокий`;
        ckdTag.className = 'r-tag t-very';
      } else {
        ckdTag.textContent = `ХБП С3 (СКФ ${Math.round(egfr)}): Высокий`;
        ckdTag.className = 'r-tag t-high';
      }
    } else {
      ckdRow.classList.remove('auto-active');
      if (!ckdChk.checked) {
        ckdTag.textContent = 'Авто при СКФ < 60';
        ckdTag.className = 'r-tag t-high';
      } else {
        ckdTag.textContent = 'ХБП отмечена вручную';
      }
    }

    // Блок диабета: показывается ТОЛЬКО когда отмечен СД, и НЕ ставит галочек сам по себе
    const dmChecked = $('c_dm').checked;
    $('dm_box').style.display = dmChecked ? 'block' : 'none';
    if (!dmChecked) {
      $('dm_tod').checked = false;
      $('dm_3rf').checked = false;
      $('dm_t1_20').checked = false;
      $('dm_10y').checked = false;
    }

    // Повторное сосудистое событие автоматически активирует АССЗ
    if ($('c_rec').checked) {
      $('c_ascvd').checked = true;
    }

    const isAscvd = $('c_ascvd').checked;
    const isRec   = $('c_rec').checked;
    const isFh    = $('c_fh').checked;
    const isCkd   = ckdChk.checked;
    const ckdSev  = (egfr !== null && egfr < 30);

    // Модификаторы Box 1 (ESC/EAS 2025)
    const modList = [];
    if ($('m_fam').checked) modList.push('семейный анамнез ранних ССЗ (М <55, Ж <60)');
    if ($('m_plaque').checked) modList.push('субклинический атеросклероз (бляшка <50% / CAC 1–300)');
    if ($('m_lpa').checked) modList.push('повышенный Лп(а) >50 мг/дл (>105 нмоль/л)');
    if ($('m_crp').checked) modList.push('стойко повышенный hs-CRP >2 мг/л');
    if ($('m_auto').checked) modList.push('хроническое аутоиммунное/воспалительное заболевание');
    if ($('m_hiv').checked) modList.push('ВИЧ-инфекция');
    if ($('m_preg').checked) modList.push('преждевременная менопауза / преэклампсия');
    if ($('m_stress').checked) modList.push('психосоциальный стресс / психическое расстройство / депривация');
    if ($('m_osa').checked) modList.push('синдром обструктивного апноэ сна (СОАС)');
    if ($('m_sed').checked) modList.push('гиподинамия / этническая группа высокого риска');
    if (bmi !== null && bmi >= 30) modList.push(`ожирение (ИМТ ${bmi.toFixed(1)} кг/м²)`);

    // Расчет базового балла по шкале
    let scaleName = '', pct = null, lifePct = null, baseCat = 'low', riskAge = null;
    if (age < 40) {
      scaleName = 'ACC/AHA ASCVD (20–39 лет)';
      const res = calcASCVD2039(age, sex, smk, sbp, bpMeds, tc, hdl, dmChecked ? 1 : 0);
      pct = res.r10;
      lifePct = res.life;
      baseCat = lifePct >= 39 ? 'mod' : 'low';
      $('young_box').style.display = 'block';
      $('young_txt').innerHTML = `10-летний риск ASCVD: <b>${pct.toFixed(1)}%</b> • Пожизненный риск (Lifetime Risk): <b>${lifePct}%</b> (эталон при идеальном профиле без ФР: <b>${sex==='m'?'5%':'8%'}</b>).`;
    } else {
      $('young_box').style.display = 'none';
      scaleName = age >= 70 ? 'ESC/EAS SCORE2-OP (70–89 лет)' : 'ESC/EAS SCORE2 (40–69 лет)';
      pct = calcSCORE2(age, sex, smk, sbp, tc, hdl, reg);
      riskAge = calcRiskAge(pct, sex, reg);
      // Единые пороги ESC/EAS 2025 Table 3 для всех возрастов: <2% низкий, 2-<10% умеренный, 10-<20% высокий, >=20% очень высокий
      if (pct >= 20) baseCat = 'very';
      else if (pct >= 10) baseCat = 'high';
      else if (pct >= 2) baseCat = 'mod';
      else baseCat = 'low';
    }

    // Итоговая категория по ESC/EAS 2025 Table 3 + Box 1
    let cat = baseCat;
    let reasons = [];

    const rank = { low: 1, mod: 2, high: 3, very: 4, ext: 5 };
    const setMinCat = (newCat, reason) => {
      if (rank[newCat] > rank[cat]) cat = newCat;
      if (reason) reasons.push(reason);
    };

    // Проверка значимо повышенного единичного ФР (Table 3: Высокий риск)
    if (sbp >= 180 || dbp >= 110) setMinCat('high', `выраженная АГ (${sbp}/${dbp} мм рт.ст. ≥ 180/110)`);
    if ((ldl !== null && ldl > 4.9) || tc > 8.0) setMinCat('high', `выраженная гиперхолестеринемия (${ldl!==null?'ХС-ЛНП '+ldl.toFixed(2):'ОХ '+tc.toFixed(1)} ммоль/л)`);
    if (isFh) setMinCat('high', 'семейная гиперхолестеринемия (СГХС)');

    // ХБП (Table 3)
    if (isCkd) {
      if (ckdSev) setMinCat('very', `тяжелая ХБП С4–5 (СКФ ${Math.round(egfr)} < 30 мл/мин)`);
      else setMinCat('high', `умеренная ХБП (${egfr ? 'СКФ '+Math.round(egfr)+' мл/мин' : 'С3'})`);
    }

    // Сахарный диабет (Table 3)
    if (dmChecked) {
      const dmVery = $('dm_tod').checked || $('dm_3rf').checked || $('dm_t1_20').checked;
      const dmHigh = $('dm_10y').checked || smk || sbp >= 140 || bpMeds || (ldl !== null && ldl >= 3.0) || (bmi !== null && bmi >= 30);
      if (dmVery) setMinCat('very', 'СД с поражением органов-мишеней / ≥3 больших ФР / СД1 >20 лет');
      else if (dmHigh) setMinCat('high', 'СД длительностью ≥10 лет или с дополнительным ФР без ПОМ');
      else setMinCat('mod', 'СД без ПОМ и других ФР (длительность <10 лет)');
    }

    // Документированное АССЗ и Экстремальный риск (Table 3 + Класс IIb)
    if (isAscvd) setMinCat('very', 'документированное АССЗ (клинически или по визуализации >50% / CAC >300)');
    if (isRec) setMinCat('ext', 'повторное сосудистое событие за 2 года на фоне максимально переносимых статинов (Класс IIb)');

    // Применение модификаторов Box 1 (ESC/EAS 2025, Класс IIa, B) при умеренном риске (2% - <10%) или вблизи порога
    let modApplied = false;
    if (modList.length > 0 && (cat === 'mod' || (cat === 'low' && pct !== null && pct >= 1.5))) {
      setMinCat('high', `реклассификация вверх по модификаторам Box 1 ESC/EAS 2025 (Класс IIa): ${modList.join('; ')}`);
      modApplied = true;
    } else if ($('m_hiv').checked && age >= 40) {
      reasons.push('ВИЧ-инфекция в возрасте ≥40 лет: показана терапия статинами независимо от балла SCORE2 (ESC/EAS 2025, Класс I, B)');
    }

    // Отрисовка баннера результата
    const meta = {
      low:  { cls:'b-low',  name:'Низкий риск',        ldlTgt:'< 3,0 ммоль/л', nonHdlTgt:'< 3,8 ммоль/л', apob:'< 100 мг/дл', red50:false },
      mod:  { cls:'b-mod',  name:'Умеренный риск',     ldlTgt:'< 2,6 ммоль/л', nonHdlTgt:'< 3,4 ммоль/л', apob:'< 100 мг/дл', red50:false },
      high: { cls:'b-high', name:'Высокий риск',       ldlTgt:'< 1,8 ммоль/л и снижение ≥50%', nonHdlTgt:'< 2,6 ммоль/л', apob:'< 80 мг/дл', red50:true },
      very: { cls:'b-very', name:'Очень высокий риск', ldlTgt:'< 1,4 ммоль/л и снижение ≥50%', nonHdlTgt:'< 2,2 ммоль/л', apob:'< 65 мг/дл', red50:true },
      ext:  { cls:'b-ext',  name:'Экстремальный риск', ldlTgt:'< 1,0 ммоль/л и снижение ≥50%', nonHdlTgt:'< 1,8 ммоль/л', apob:'< 55 мг/дл', red50:true }
    }[cat];

    const banner = $('banner');
    banner.className = `banner ${meta.cls}`;
    $('b_scale').textContent = scaleName;
    $('b_pct').textContent = pct !== null ? `${pct.toFixed(1)}%` : '—';
    $('b_cat').textContent = meta.name;
    $('b_sub').textContent = age < 40
      ? `Пожизненный риск ASCVD: ${lifePct}% • Эталон без ФР: ${sex==='m'?'5%':'8%'}`
      : `Единые пороги ESC/EAS 2025: <2% низкий • 2–<10% умеренный • 10–<20% высокий • ≥20% оч. высокий`;
    $('b_r_lbl').textContent = age < 40 ? 'Эталон ASCVD' : 'Возраст риска';
    $('b_rage').textContent = age < 40 ? `${sex==='m'?'5%':'8%'}` : `${riskAge} лет`;
    $('b_rsub').textContent = age < 40 ? `Паспортный: ${age} лет` : `Паспортный возраст: ${age} лет`;

    // Обоснование категории риска
    let whyHtml = `<b>Итоговая категория — ${meta.name} (ESC/EAS 2025, Table 3):</b> `;
    if (reasons.length > 0) {
      whyHtml += `определена с учетом критериев: ${reasons.join('; ')}.`;
    } else {
      whyHtml += `определена напрямую по расчетному 10-летнему риску ${scaleName} (${pct.toFixed(1)}%).`;
    }
    if (modList.length > 0 && !modApplied && rank[cat] >= 3) {
      whyHtml += `<br><i>Дополнительные модификаторы риска (Box 1): ${modList.join('; ')}.</i>`;
    }
    $('why_box').innerHTML = whyHtml;

    // Противопоказания
    const pPreg  = $('p_preg').checked;
    const pLiver = $('p_liver').checked;
    const pMyo   = $('p_myo').checked;
    const pDdi   = $('p_ddi').checked;
    const pGall  = $('p_gall').checked;
    const pAf    = $('p_af').checked;
    const pAngio = $('p_angio').checked;
    const pKal   = $('p_kal').checked;
    const pAvb   = $('p_avb').checked;
    const pAsth  = $('p_asth').checked;
    const pGout  = $('p_gout').checked;
    const pDiur  = $('p_diur').checked;
    const pSpiro = $('p_spiro').checked;
    const pBleed = $('p_bleed').checked;

    const noStatin = pPreg || pLiver || pMyo;
    const noBb = pAvb || pAsth;
    const noRaas = pPreg || pKal;
    const noAcei = noRaas || pAngio;
    const noThiazide = pPreg || pGout || pDiur || (egfr !== null && egfr < 30);
    const noFibrate = pPreg || pLiver || pGall || (egfr !== null && egfr < 30);

    // 1. Гиполипидемическая терапия (ESC/EAS 2025)
    let lipidLines = [];
    lipidLines.push(`<li><b>Целевые уровни (ESC/EAS 2025):</b> ХС-ЛНП <b>${meta.ldlTgt}</b>, не-ЛПВП <b>${meta.nonHdlTgt}</b>, АпоВ <b>${meta.apob}</b>.</li>`);

    const needDrug = (cat === 'very' || cat === 'ext')
      || (cat === 'high' && (ldl === null || ldl >= 1.8 || isAscvd || isCkd || dmChecked || isFh || ($('m_hiv').checked && age >= 40)))
      || (cat === 'mod' && (ldl !== null && ldl >= 2.6))
      || (cat === 'low' && (ldl !== null && ldl >= 3.0));

    if (noStatin) {
      let stWhy = pPreg ? 'беременность/лактация' : (pLiver ? 'активное заболевание печени / АЛТ, АСТ > 3 ВГН' : 'миопатия / КФК > 5 ВГН');
      lipidLines.push(`<li><span class="warn-txt">Статины противопоказаны (${stWhy}).</span> При отсутствии беременности и сохранении показаний рассмотреть <b>Эзетимиб 10 мг/сут</b>${!pGall ? ' + <b>Бемпедоевая кислота 180 мг/сут</b>' : ''} или ингибиторы PCSK9 (<b>Алирокумаб / Эволокумаб / Инклисиран</b>).</li>`);
    } else if (needDrug) {
      let stReg = meta.red50
        ? (egfr !== null && egfr < 30 ? '<b>Аторвастатин 40–80 мг/сут</b> (розувастатин противопоказан при СКФ < 30 мл/мин)' : (egfr !== null && egfr < 60 ? '<b>Аторвастатин 40–80 мг/сут</b> или <b>Розувастатин 20 мг/сут</b> (макс. 20 мг при СКФ 30–59 мл/мин)' : '<b>Розувастатин 20–40 мг/сут</b> или <b>Аторвастатин 40–80 мг/сут</b>'))
        : '<b>Розувастатин 10–20 мг/сут</b> или <b>Аторвастатин 20–40 мг/сут</b>';
      if ($('m_hiv').checked) {
        stReg = '<b>Питавастатин 4 мг/сут</b> или <b>Розувастатин 10–20 мг/сут</b> (с учетом межлекарственных взаимодействий с антиретровирусной терапией; симвастатин и ловастатин противопоказаны)';
      } else if (pDdi) {
        stReg = '<b>Питавастатин 2–4 мг/сут</b> или <b>Правастатин / Флувастатин</b> (безопасны при приеме циклоспорина и ингибиторов CYP3A4)';
      }
      lipidLines.push(`<li><b>1-я линия (Класс I):</b> высокоинтенсивная терапия статинами — ${stReg}.</li>`);
      if (cat === 'very' || cat === 'ext' || (ldl !== null && ldl > 3.6)) {
        lipidLines.push(`<li><b>Комбинированная терапия (Класс I / IIa):</b> при недостижении цели через 4–6 недель (или сразу при очень высоком/экстремальном риске и исходно высоком ХС-ЛНП) добавить <b>Эзетимиб 10 мг/сут</b>; при сохранении ХС-ЛНП выше цели — <b>Бемпедоевую кислоту 180 мг/сут</b> (Класс I, B${pGall?', осторожно при ЖКБ':''}) и/или ингибитор PCSK9 (<b>Алирокумаб 75–150 мг</b>, <b>Эволокумаб 140 мг</b> раз в 2 нед. или <b>Инклисиран 284 мг</b>).</li>`);
      }
      if (age >= 70 && !isAscvd && (cat === 'high' || cat === 'very')) {
        lipidLines.push(`<li><b>Рекомендация для возраста ≥ 70 лет (ESC/EAS 2025, Класс IIb, B):</b> при первичной профилактике у пациентов ≥ 70 лет с высоким/очень высоким риском инициация терапии статинами может быть рассмотрена с оценкой сопутствующей патологии и переносимости.</li>`);
      }
    } else {
      lipidLines.push(`<li><b>Тактика (Класс I):</b> немедикаментозная модификация образа жизни (средиземноморский тип питания, ограничение насыщенных жиров < 10% и трансжиров, регулярная аэробная нагрузка ≥ 150 мин/нед). Повторная оценка липидограммы и риска через 6–12 месяцев.</li>`);
    }

    // 2. Гипертриглицеридемия (ESC/EAS 2025 + МЗ РБ № 38)
    let tgLines = [];
    if (tg > 1.7) {
      tgLines.push(`<li><b>Базовая коррекция (ТГ ${tg.toFixed(2)} > 1,7 ммоль/л, Класс I):</b> строгое ограничение простых углеводов, фруктозы и полное исключение алкоголя; снижение массы тела при ИМТ ≥ 25 кг/м², регулярная физическая активность.</li>`);
      if (tg > 8.5) {
        tgLines.push(`<li><b>Тяжелая гипертриглицеридемия (> 8,5 ммоль/л, риск острого панкреатита):</b> строгая безжировая диета (< 10–15% суточной калорийности). ${noFibrate ? '<span class="warn-txt">Фенофибрат противопоказан (ЖКБ / патология печени / СКФ < 30).</span>' : '<b>Фенофибрат 145 мг/сут</b>.'} При подтвержденном синдроме семейной хиломикронемии (ФСХ) рассмотреть <b>Воланесорсен 300 мг/нед п/к</b> (ESC/EAS 2025, Класс IIa, B${pLiver?' — противопоказан при тяжелой патологии печени':''}).</li>`);
      } else if (tg > 5.6) {
        tgLines.push(`<li><b>Выраженная гипертриглицеридемия (> 5,6 ммоль/л, профилактика панкреатита):</b> ${noFibrate ? '<span class="warn-txt">Фенофибрат противопоказан (ЖКБ / патология печени / СКФ < 30); назначить высокие дозы n-3 ПНЖК (2–4 г/сут) под контролем липидограммы.</span>' : '<b>Фенофибрат 145 мг/сут</b> + при необходимости <b>n-3 ПНЖК 2–4 г/сут</b>.'}</li>`);
      } else {
        if ((cat === 'high' || cat === 'very' || cat === 'ext') && tg >= 1.5) {
          tgLines.push(`<li><b>Высокий / очень высокий риск с гипертриглицеридемией (ESC/EAS 2025, Класс IIa, B):</b> на фоне статинотерапии рассмотреть добавление <b>n-3 ПНЖК (в т.ч. икозапент этил 2 г × 2 р/сут)</b>${(pAf||pBleed)?' <span class="warn-txt">(осторожно: повышен риск ФП и кровотечений!)</span>':''}.</li>`);
        }
        if (tg > 2.3 && (cat === 'high' || cat === 'very' || cat === 'ext')) {
          tgLines.push(`<li><b>Атерогенная дислипидемия (ESC/EAS 2025, Класс IIb):</b> при сохранении ТГ > 2,3 ммоль/л на фоне достигнутого целевого ХС-ЛНП ${noFibrate ? '<span class="warn-txt">(фенофибрат исключен из-за ЖКБ / печени / СКФ < 30)</span>' : 'может быть рассмотрено добавление <b>Фенофибрата 145 мг/сут</b>'}.</li>`);
        }
      }
    }

    // 3. Контроль АД и ЧСС (Протокол МЗ РБ № 38 от 25.04.2026)
    let bpLines = [];
    const tgtBp = (age >= 65 || isCkd) ? '130–139 / < 80 мм рт.ст. (при хорошей переносимости — 120–129/70–79 мм рт.ст.)' : '120–129 / 70–79 мм рт.ст. (не ниже 120/70 мм рт.ст.)';
    bpLines.push(`<li><b>Целевой уровень АД (Протокол МЗ РБ № 38):</b> <b>${tgtBp}</b>. Ограничение поваренной соли < 5 г/сут, контроль массы тела, отказ от курения.</li>`);

    if (sbp >= 140 || dbp >= 90 || bpMeds) {
      let raasDrug = '';
      if (noRaas) {
        raasDrug = `<span class="warn-txt">иАПФ и БРА противопоказаны (${pPreg?'беременность':'гиперкалиемия > 5,0 ммоль/л / двусторонний стеноз почечных артерий'})</span>`;
      } else if (pAngio) {
        raasDrug = `<b>БРА</b> (Валсартан 80–160 мг / Кандесартан 8–16 мг / Телмисартан 40–80 мг; иАПФ исключены из-за отека Квинке / кашля)`;
      } else {
        raasDrug = `<b>иАПФ</b> (Периндоприл 5–10 мг / Рамиприл 5–10 мг / Лизиноприл 10–20 мг) или <b>БРА</b> (Валсартан / Кандесартан / Телмисартан)`;
      }

      let ccbDrug = `<b>дигидропиридиновый БКК</b> (Амлодипин 5–10 мг / Лерканидипин 10–20 мг)`;
      let diurDrug = '';
      if (noThiazide) {
        let dWhy = pPreg ? 'беременность' : (pGout ? 'подагра в анамнезе' : (pDiur ? 'гипокалиемия / непереносимость сульфонамидов' : 'СКФ < 30 мл/мин'));
        diurDrug = egfr !== null && egfr < 30
          ? `<span class="warn-txt">тиазидные/тиазидоподобные диуретики противопоказаны (СКФ < 30 мл/мин) — при задержке жидкости использовать петлевой диуретик (Торасемид 5–10 мг)</span>`
          : `<span class="warn-txt">тиазидные/тиазидоподобные диуретики исключены (${dWhy})</span>`;
      } else {
        diurDrug = `<b>тиазидоподобный/тиазидный диуретик</b> (Индапамид 1,5–2,5 мг / Хлорталидон 12,5–25 мг / ГХТЗ 12,5–25 мг)`;
      }

      if (!bpMeds && (sbp >= 140 || dbp >= 90)) {
        let step1 = '';
        if (noRaas) {
          step1 = noThiazide ? `${ccbDrug} + ${noBb ? 'альфа-блокатор / агонист I1-рецепторов (Моксонидин 0,2–0,4 мг)' : 'бета-адреноблокатор'}` : `${ccbDrug} + ${diurDrug}`;
        } else if (noThiazide) {
          step1 = `${raasDrug} + ${ccbDrug}`;
        } else {
          step1 = `${raasDrug} + ${ccbDrug} (или ${diurDrug}) предпочтительно в виде <b>фиксированной комбинации в 1 таблетке</b>`;
        }
        bpLines.push(`<li><b>Шаг 1 (Стартовая двойная комбинация, п. 18–19 МЗ РБ № 38):</b> ${step1}.${age>=80?' У пациентов ≥ 80 лет со старческой астенией допустим старт с монотерапии.':''}</li>`);
      }

      let step2 = noRaas
        ? `${ccbDrug} + ${diurDrug} + ${noBb ? 'Моксонидин 0,2–0,4 мг / Доксазозин' : 'селективный БАБ (Бисопролол / Метопролол сукцинат)'}`
        : `${raasDrug} + ${ccbDrug} + ${diurDrug} (фиксированная тройная комбинация в 1 таблетке)`;
      bpLines.push(`<li><b>Усиление терапии / Шаг 2 (тройная комбинация, п. 20 МЗ РБ № 38):</b> при недостижении целевого АД через 2–4 недели — переход на тройную комбинацию: ${step2}.</li>`);

      let step3 = '';
      if (noRaas) {
        step3 = `<span class="warn-txt">Спиронолактон и эплеренон противопоказаны при гиперкалиемии > 5,0 ммоль/л.</span> Рассмотреть добавление ${noBb ? 'Моксонидина 0,2–0,4 мг/сут или Доксазозина 1–4 мг/сут' : 'Бисопролола 2,5–10 мг/сут или Доксазозина 1–4 мг/сут'}.`;
      } else if (pSpiro) {
        step3 = `При резистентной АГ (неэффективность 3 препаратов в оптимальных дозах, включая диуретик) — <b>Эплеренон 25–50 мг/сут (назначается по решению врачебного консилиума при непереносимости спиронолактона согласно п. 25 Протокола МЗ РБ № 38)</b>.`;
      } else {
        step3 = `При резистентной АГ — добавить <b>Спиронолактон 25–50 мг/сут</b> (под контролем калия и креатинина; при его непереносимости — <b>Эплеренон 25–50 мг/сут по решению врачебного консилиума</b> согласно п. 25 МЗ РБ № 38).`;
      }
      bpLines.push(`<li><b>Шаг 3 (Резистентная АГ, п. 24–25 МЗ РБ № 38):</b> ${step3}</li>`);
    }

    // Контроль ЧСС и бета-адреноблокаторы (жесткая блокировка при noBb)
    if (hr > 80 || isAscvd) {
      if (noBb) {
        let bbWhy = pAvb ? 'АВ-блокада II–III ст. / брадикардия < 50 уд/мин' : 'бронхиальная астма / тяжелая ХОБЛ';
        let altHr = pAvb
          ? 'верапамил, дилтиазем и ивабрадин также противопоказаны при АВ-блокаде и брадикардии'
          : 'при синусовом ритме для контроля ЧСС и стенокардии рассмотреть <b>Ивабрадин 5–7,5 мг × 2 р/сут</b> или <b>Верапамил / Дилтиазем</b> (при отсутствии ХСН со сниженной ФВ)';
        bpLines.push(`<li><span class="warn-txt">Бета-адреноблокаторы (БАБ) строго противопоказаны (${bbWhy})</span> — исключены из всех разделов терапии; ${altHr}.</li>`);
      } else {
        bpLines.push(`<li><b>Бета-адреноблокаторы (п. 21 МЗ РБ № 38):</b> показаны при ЧСС > 80 уд/мин, ИБС/постинфарктном кардиосклерозе, ХСН или фибрилляции предсердий — <b>Бисопролол 2,5–10 мг/сут</b>, <b>Метопролол сукцинат 25–200 мг/сут</b> или <b>Небиволол 2,5–10 мг/сут</b>.</li>`);
      }
    }

    // 4. Гипоурикемическая терапия (п. 22.3 Протокола МЗ РБ № 38)
    let uaLines = [];
    const hasAg = (sbp >= 140 || dbp >= 90 || bpMeds);
    const uaThresh = sex === 'f' ? 360 : 420;
    if (!isNaN(ua) && ua > uaThresh) {
      if (hasAg) {
        // 5 факторов по п. 22.3 МЗ РБ № 38: АГ, СД, дислипидемия, инсульт/ИМ, ХБП
        let uaRf = ['АГ'];
        if (dmChecked) uaRf.push('СД');
        if (tc > 5.0 || (ldl !== null && ldl > 3.0) || tg > 1.7 || (sex==='m'?hdl<1.0:hdl<1.2)) uaRf.push('дислипидемия');
        if (isAscvd) uaRf.push('ИМ/инсульт в анамнезе');
        if (isCkd) uaRf.push('ХБП');

        const strictUa = (cat === 'high' || cat === 'very' || cat === 'ext') && uaRf.length >= 2;
        const uaGoal = strictUa ? '< 300 мкмоль/л' : '< 360 мкмоль/л';
        uaLines.push(`<li><b>Показания и целевой уровень (п. 22.3 МЗ РБ № 38):</b> у пациента с АГ и гиперурикемией (${Math.round(ua)} мкмоль/л) целевой уровень мочевой кислоты составляет <b>${uaGoal}</b> (${strictUa ? `высокий/очень высокий риск и ≥ 2 ФР: ${uaRf.join(', ')}` : 'менее 2 ФР из перечня протокола или низкий/умеренный риск'}).</li>`);
        uaLines.push(`<li><b>Терапия и контроль:</b> назначить <b>Аллопуринол 100–300 мг/сут</b> (с титрацией дозы; при непереносимости — <b>Фебуксостат 80 мг/сут</b>${isAscvd?' с осторожностью при АССЗ':''}). После достижения цели — поддерживающая терапия с контролем мочевой кислоты <b>2 раза в год</b>, гипоурикемическая диета и регулярная физическая нагрузка.</li>`);
      } else {
        uaLines.push(`<li>Бессимптомная гиперурикемия (${Math.round(ua)} мкмоль/л) без артериальной гипертензии: согласно п. 22.3 Протокола МЗ РБ № 38 медикаментозная гипоурикемическая терапия не требуется (рекомендована диета и контроль уровня в динамике).</li>`);
      }
    }

    // 5. Антитромбоцитарная и нефро-/кардиопротективная терапия
    let extraLines = [];
    if (isAscvd) {
      if (pBleed) {
        extraLines.push(`<li><span class="warn-txt">Высокий риск кровотечений / язвенная болезнь в фазе обострения:</span> перед назначением АСК требуется эндоскопический контроль и обязательная гастропротекция (<b>Пантопразол 20–40 мг/сут</b>).</li>`);
      } else {
        extraLines.push(`<li><b>Антитромбоцитарная терапия (Класс I):</b> пожизненно <b>Ацетилсалициловая кислота (АСК) 75–100 мг/сут</b> (или <b>Клопидогрел 75 мг/сут</b> при непереносимости АСК).</li>`);
      }
    } else {
      extraLines.push(`<li><b>Первичная профилактика (ESC):</b> рутинное назначение АСК пациентам без подтвержденного АССЗ не рекомендуется из-за риска кровотечений (Класс III).</li>`);
    }
    if (dmChecked || isCkd) {
      extraLines.push(`<li><b>Кардионефропротекция (СД / ХБП):</b> ингибиторы НГЛТ-2 (<b>Эмпаглифлозин 10 мг/сут</b> или <b>Дапаглифлозин 10 мг/сут</b> при СКФ ≥ 20 мл/мин) для снижения риска прогрессирования ХБП и госпитализаций по поводу ХСН.</li>`);
    }

    // Сборка HTML-карточек рекомендаций
    let recHtml = `<div class="rec-card"><h4>1. Гиполипидемическая терапия (ESC/EAS Focused Update 2025)</h4><ul>${lipidLines.join('')}</ul></div>`;
    if (tgLines.length > 0) {
      recHtml += `<div class="rec-card"><h4>2. Коррекция гипертриглицеридемии (ESC/EAS 2025 + МЗ РБ № 38)</h4><ul>${tgLines.join('')}</ul></div>`;
    }
    recHtml += `<div class="rec-card"><h4>${tgLines.length>0?'3':'2'}. Контроль АД и ЧСС (Клинический протокол МЗ РБ № 38)</h4><ul>${bpLines.join('')}</ul></div>`;
    if (uaLines.length > 0) {
      recHtml += `<div class="rec-card"><h4>${tgLines.length>0?'4':'3'}. Гипоурикемическая терапия (п. 22.3 Протокола МЗ РБ № 38)</h4><ul>${uaLines.join('')}</ul></div>`;
    }
    recHtml += `<div class="rec-card"><h4>${(tgLines.length>0?1:0)+(uaLines.length>0?1:0)+3}. Антитромбоцитарная и органопротективная терапия</h4><ul>${extraLines.join('')}</ul></div>`;

    $('rec_box').innerHTML = recHtml;

    // Текст отчета для медкарты
    window.__reportText = [
      `ОЦЕНКА СЕРДЕЧНО-СОСУДИСТОГО РИСКА (ESC/EAS 2025 + ПРОТОКОЛ МЗ РБ № 38)`,
      `Пациент: ${sex==='m'?'Мужчина':'Женщина'}, ${age} лет | АД: ${sbp}/${dbp} мм рт.ст. | ЧСС: ${hr} уд/мин | Курение: ${smk?'Да':'Нет'}`,
      `Липиды: ОХ ${tc.toFixed(2)}, ХС-ЛВП ${hdl.toFixed(2)}, ТГ ${tg.toFixed(2)}, ${ldl!==null?'ХС-ЛНП '+ldl.toFixed(2):'ХС-ЛНП н/д'}, не-ЛПВП ${nonHdl.toFixed(2)} ммоль/л`,
      `${egfr?'СКФ (CKD-EPI): '+Math.round(egfr)+' мл/мин | ':''}${bmi?'ИМТ: '+bmi.toFixed(1)+' кг/м² | ':''}${!isNaN(ua)&&ua>0?'Мочевая кислота: '+Math.round(ua)+' мкмоль/л':''}`,
      `Шкала: ${scaleName} — ${pct!==null?pct.toFixed(1)+'%':'—'}${riskAge?' (Возраст риска: '+riskAge+' лет)':''}`,
      `Итоговая категория риска: ${meta.name.toUpperCase()}`,
      `Целевой ХС-ЛНП: ${meta.ldlTgt} | не-ЛПВП: ${meta.nonHdlTgt} | АпоВ: ${meta.apob}`,
      `Обоснование: ${whyHtml.replace(/<[^>]+>/g,'')}`,
      `\nРЕКОМЕНДАЦИИ ПО ЛЕЧЕНИЮ:`,
      recHtml.replace(/<\/li>/g,'\n').replace(/<\/h4>/g,'\n').replace(/<[^>]+>/g,'• ').replace(/• \n/g,'\n').trim()
    ].join('\n');
  }

  document.querySelectorAll('input, select').forEach(el => {
    el.addEventListener('input', update);
    el.addEventListener('change', update);
  });

  $('btn_copy').addEventListener('click', () => {
    if (!window.__reportText) return;
    navigator.clipboard.writeText(window.__reportText).then(() => {
      const btn = $('btn_copy');
      const old = btn.textContent;
      btn.textContent = '✓ Заключение скопировано в буфер обмена';
      setTimeout(() => btn.textContent = old, 2200);
    });
  });

  update();
})();
