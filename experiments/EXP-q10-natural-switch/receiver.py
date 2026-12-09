#!/usr/bin/env python3
"""Проверка данных одного опыта ToV (1,1), +x, W=0, четыре сигнала.

  python experiments/EXP-q10-natural-switch/receiver.py --template > trial.json
  python experiments/EXP-q10-natural-switch/receiver.py --score trial.json
  python experiments/EXP-q10-natural-switch/receiver.py --self-test

Шаблон содержит пустые поля. Заполняйте их по первичным записям и
независимой калибровке. Идентификаторы служат для сопоставления записей.
Происхождение, естественный характер переключения и привязку события
к лучу удостоверяет система сбора. Скрипт не управляет установкой.

trial_id объединяет три журнала. switch_event в первых двух обозначает одно
пересечение изменения среды с +x. area.density есть dA/dOmega на этом
пересечении в единицах исходной калибровки. area.error включает погрешность
площади и временного совмещения. probe.ticks — четыре собственные отметки
одного зонда по порядку радиусов 0.20, 0.45, 0.75, 1.10. После второго
приёма зонд свободен. source регистрирует именованный контакт. records —
ссылки или локаторы первичных записей соответствующих каналов.

В calibration указываются гарантированные, а не среднеквадратичные пределы:
tick_error на отметку, chi_bounds для E/M, predicted_area_error для
неопределённости предсказанной площади (включая исходную калибровку),
extra_raw_ratio_error для прочих систематик каждого из двух сырых отношений
(среднего и позднего интервалов к первому, включая положения
четырёх приёмных срезов). При неизвестном пределе оставьте null. Число 0
допустимо только при обоснованном пренебрежении этим вкладом. Полуширины
не складываются в квадратурах. Требуется постоянный масштаб счётчика
на четырёх приёмах в пределах учтённого дрейфа. source, area и probe
могут быть записаны одной системой по независимым каналам.

Предел модели: кинетический источник Q10, R0=3/8, R1=9/32, круглый экран,
однородные участки. Монотонный расчёт диапазона по площади реализован
для переключения от второго до четвёртого приёмного среза включительно.
Основной conditional_verdict оценивает две исходные величины: площадь и
отношение позднего интервала к первому. Отдельный timing_shape_control
проверяет поздний интервал относительно среднего без калибровки отдачи;
эти проверки имеют общие отметки и не дают независимых p-значений.
Режимы источника, площади, зонда: natural, passive_at_switch,
independent_ticks. Нумерация атомов и начало слова такие же, как в отчёте.
"""
import argparse
import copy
import json
import math
import sys
from pathlib import Path

CUTS = (0.20, 0.45, 0.75, 1.10)
R0, R1 = 3/8, 9/32
DOMAIN = (CUTS[1]**2, CUTS[3]**2)
F0 = math.sqrt(R0/2)
MODEL_AREA = {
    'radius': 0.75**2,
    'affine': (math.sin(1.5*math.asin(0.5*F0))/F0)**2,
}
TEMPLATE = {
    'source': {'trial_id': None, 'record': None, 'switch_event': None,
               'mode': None, 'word': None, 'named_seams': None,
               'initial_carriers': None, 'after_Q_word': None,
               'after_Q_carriers': None},
    'area': {'trial_id': None, 'record': None, 'switch_event': None,
             'mode': None, 'generator': None, 'density': None, 'error': None},
    'probe': {'trial_id': None, 'record': None, 'mode': None,
              'cut_radii': None, 'ticks': [None]*4},
    'calibration': {'record': None, 'tick_error': None, 'chi_bounds': [None, None],
                    'predicted_area_error': None, 'extra_raw_ratio_error': None},
}


def number(x, description):
    if type(x) not in (int, float) or not math.isfinite(x) or x < 0:
        raise ValueError(f'Нужен конечный неотрицательный предел или отсчёт: {description}')
    return x


def nonempty(x, description):
    if not isinstance(x, str) or not x.strip():
        raise ValueError(f'Отсутствует {description}')
    return x


def intersection(a, b):
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    return (lo, hi) if lo <= hi else None


def intervals(area):
    # On DOMAIN, u(.45)-u(.20) always belongs to the initial medium.
    s = math.sqrt(area)
    f = math.sqrt(R1/2)
    amp = math.sqrt(1 - (R0-R1)*area/2)
    def u(r):
        pre = math.asin(F0 * min(r, s))/F0
        if r <= s:
            return pre
        return pre + (math.asin(f*r/amp) - math.asin(f*s/amp))/f
    u0, u1, u2, u3 = map(u, CUTS)
    return ((u2-u1)/(u1-u0), (u3-u2)/(u1-u0))


def clock_band(area_range, chi, extra):
    lo, hi = area_range
    if lo < DOMAIN[0] or hi > DOMAIN[1]:
        return None
    return (math.sqrt(1+2*chi[0])*intervals(lo)[1]-extra,
            math.sqrt(1+2*chi[1])*intervals(hi)[1]+extra)


def shape_band(area_range, chi, extra):
    lo, hi = area_range
    if lo < DOMAIN[0] or hi > DOMAIN[1]:
        return None
    # J and K separately grow or stay constant here. Their ratio need not.
    jlo, klo = intervals(lo)
    jhi, khi = intervals(hi)
    gmin = math.sqrt(1+2*chi[0])
    if gmin*jlo <= extra:
        return None
    return (max(0, gmin*klo-extra)/(gmin*jhi+extra),
            (gmin*khi+extra)/(gmin*jlo-extra))


def score(data, control=False):
    src, area, probe, cal = (data[k] for k in ('source', 'area', 'probe', 'calibration'))
    for part in (src, area, probe, cal):
        nonempty(part['record'], 'ссылка на первичную запись или калибровку')
    trial = nonempty(src['trial_id'], 'идентификатор опыта')
    event = nonempty(src['switch_event'], 'идентификатор события переключения на луче')
    if not (trial == area['trial_id'] == probe['trial_id'] and event == area['switch_event']):
        raise ValueError('Несогласованные идентификаторы опыта или события')
    modes = ('synthetic',)*3 if control else ('natural', 'passive_at_switch', 'independent_ticks')
    if (src['mode'], area['mode'], probe['mode']) != modes:
        raise ValueError('Нужны режимы natural / passive_at_switch / independent_ticks')
    if (src['word'] != [1,5,2,1,5,2] or src['named_seams'] != [[1,2],[4,5]]
            or src['initial_carriers'] != [[3,0]]*2):
        raise ValueError('Другое именованное приготовление')
    if src['after_Q_word'] != [1,3,1,3] or src['after_Q_carriers'] != [[4,1]]*2:
        raise ValueError('Источник расходится с исходным условием оптического теста')
    if area['generator'] != '+x' or probe['cut_radii'] != list(CUTS):
        raise ValueError('Другая оптическая подготовка')
    a = number(area['density'], 'площадь')
    ea = number(area['error'], 'ошибка площади и привязки')
    ep = number(cal['predicted_area_error'], 'погрешность прогноза площади')
    extra = number(cal['extra_raw_ratio_error'], 'систематика отношения')
    delta = number(cal['tick_error'], 'ошибка отметки')
    chi = [number(n, 'граница E/M') for n in cal['chi_bounds']]
    if len(chi) != 2 or not chi[0] <= 1/8 <= chi[1]:
        raise ValueError('Калибровка E/M должна охватывать 1/8')
    t = probe['ticks']
    if not isinstance(t, list) or len(t) != 4 or any(type(x) != int for x in t):
        raise ValueError('Нужны четыре целые первичные отметки')
    gaps = [y-x for x, y in zip(t, t[1:])]
    if min(gaps) <= 2*delta:
        raise ValueError('Порядок сигналов или положительность интервалов не разрешены')
    C, B, D = gaps
    shape = ((D-2*delta)/(B+2*delta), (D+2*delta)/(B-2*delta))
    ratio = ((D-2*delta)/(C+2*delta), (D+2*delta)/(C-2*delta))
    measured = (max(0., a-ea), a+ea)
    def timing_matches(area_range):
        band = clock_band(area_range, chi, extra)
        return None if band is None else intersection(band, ratio) is not None
    branches = {}
    for name, nominal in MODEL_AREA.items():
        allowed = (nominal-ep, nominal+ep)
        total = clock_band(allowed, chi, extra)
        overlap = intersection(measured, allowed)
        common = False if overlap is None else timing_matches(overlap)
        shape_pred = shape_band(allowed, chi, extra)
        branches[name] = {'timing_shape_control': None if shape_pred is None else intersection(shape, shape_pred) is not None,
                          'area_compatible': overlap is not None,
                          'timing_compatible': None if total is None else intersection(total, ratio) is not None,
                          'joint_compatible': common}
    survivors = [k for k, row in branches.items() if row['joint_compatible'] is True]
    unknown = any(row['joint_compatible'] is None for row in branches.values())
    verdict = ('outside_implemented_optical_range' if unknown else
               'both_compatible' if len(survivors)==2 else
               survivors[0]+'_only' if survivors else 'neither_compatible')
    return dict(trial_id=trial, area_density_bounds=measured, raw_ratio_bounds=ratio,
                late_to_middle_bounds=shape,
                optics_at_measured_area_compatible=timing_matches(measured),
                branches=branches, conditional_verdict=verdict)


def self_test():
    def sample(name, area_name=None):
        d = copy.deepcopy(TEMPLATE)
        for part in d.values():
            part['record'] = 'in-memory synthetic control'
        for key in ('source','area','probe'):
            d[key].update(trial_id='synthetic', mode='synthetic')
        d['source'].update(switch_event='edge', word=[1,5,2,1,5,2],
                           named_seams=[[1,2],[4,5]], initial_carriers=[[3,0]]*2,
                           after_Q_word=[1,3,1,3], after_Q_carriers=[[4,1]]*2)
        d['area'].update(switch_event='edge', generator='+x',
                         density=MODEL_AREA[area_name or name], error=0.00001)
        j = {'radius': 1.230787226217, 'affine': 1.230782707020}[name]
        raw = {'radius': 1.678718156697, 'affine': 1.678204555990}[name]
        C = 100000
        second = C + round(C*math.sqrt(1.25)*j)
        d['probe'].update(cut_radii=list(CUTS), ticks=[0,C,second,second+round(C*raw)])
        d['calibration'].update(tick_error=1, chi_bounds=[0.125,0.125],
                                predicted_area_error=0, extra_raw_ratio_error=0)
        return d
    for name, expected in [('radius',1.678718156697),('affine',1.678204555990)]:
        assert abs(math.sqrt(1.25)*intervals(MODEL_AREA[name])[1]-expected) < 1e-11
        d = sample(name)
        out = score(d, True)
        assert out['conditional_verdict']==name+'_only' and out['branches'][name]['timing_shape_control']
        d['probe']['ticks'] = [t+10**18 for t in d['probe']['ticks']]
        assert score(d, True)['conditional_verdict']==name+'_only'
    shifted = sample('radius')
    shifted['probe']['ticks'][2:] = [x+1000 for x in shifted['probe']['ticks'][2:]]
    shifted_out = score(shifted, True)
    assert shifted_out['conditional_verdict'] == 'radius_only'
    assert shifted_out['branches']['radius']['timing_shape_control'] is False
    crossed = score(sample('affine','radius'), True)
    assert crossed['conditional_verdict']=='neither_compatible'
    assert crossed['optics_at_measured_area_compatible'] is False
    broad = sample('radius')
    broad['area']['error'] = 0.02
    broad['calibration']['tick_error'] = 30
    assert score(broad, True)['conditional_verdict']=='both_compatible'
    for field, key, value in [('source','mode','forced_at_radius'), ('area','switch_event','wrong'),
                              ('probe','ticks',[0,1,2,3]), ('probe','ticks',[0,100000,240000])]:
        d = sample('radius')
        d[field][key] = value
        try:
            score(d, True)
        except ValueError:
            continue
        raise AssertionError((field,key))
    try:
        score(sample('radius'))
    except ValueError:
        pass
    else:
        raise AssertionError('Synthetic data entered normal mode')



if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--score',type=Path)
    g.add_argument('--self-test',action='store_true')
    g.add_argument('--template',action='store_true')
    ns = ap.parse_args()
    try:
        if ns.self_test:
            self_test()
            print("Synthetic controls passed. No independent observations processed.")
        else:
            out = TEMPLATE if ns.template else score(json.loads(ns.score.read_text(encoding='utf-8')))
            print(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False))
    except (ValueError, KeyError, TypeError, OSError, OverflowError) as err:
        sys.exit(f'INCOMPLETE / INPUT ERROR: {err}')
