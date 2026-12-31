"""Generate the Chinese navigation sheet from results.json and final page labels."""
from pathlib import Path
import json, re, html
D=json.loads(Path('data/results.json').read_text())
T=D['tables']
aux=Path('standalone/fibonacci_drift.aux')
if aux.exists():
    pages={k:[num,int(p)] for k,num,p in re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]+)\}\{(\d+)\}',aux.read_text())}
    Path('data/pages.json').write_text(json.dumps(pages,indent=1,ensure_ascii=False)+'\n')
else:
    pages=json.loads(Path('data/pages.json').read_text())
def make(external=False):
    pdf='pdf/fibonacci_drift_v3.pdf' if external else 'fibonacci_drift.pdf'
    raw='fibonacci_drift_v3_data.json' if external else 'data/results.json'
    def page(k,title=None):
        num,p=pages[k]
        label=(title or ('表 '+num if k.startswith('tab:') else num))
        return f'<a href="{pdf}#page={p}">{label} · p.{p}</a>'
    def tb(cols,rows):
        h=''.join('<th>'+s+'</th>' for s in cols)
        return '<div class="scroll"><table><thead><tr>'+h+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(v)+'</td>' for v in r)+'</tr>' for r in rows)+'</tbody></table></div>'
    def logs(names):
        a=[]
        for f in names.split():
            f=f if '/' in f else 'logs/'+f+'.log'
            assert Path(f).exists(),f
            a.append('<code>'+f+'</code>' if external else '<a href="'+f+'"><code>'+f+'</code></a>')
        return ' &nbsp; '.join(a)
    def subsection(s,t):return '<h2>'+s+'</h2><p>'+t+'</p>'
    def refs(*a):return ' &nbsp; '.join(page('tab:'+k) for k in a)
    def formula(s):return s.replace(r'\cdot10^{',' × 10<sup>').replace('}','</sup>').replace('-','−')
    z=['''<!DOCTYPE html><html lang="zh-Hans"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Fibonacci Julia 集 · 数值核查索引</title>
<style>
*{box-sizing:border-box}html{background:#f1f5f6;color:#122c3c;font:16px/1.7 system-ui,sans-serif}body{margin:1.5em auto;max-width:1090px;background:white;padding:clamp(16px,4.5vw,60px);border-top:6px solid #095f65}h1,h2{line-height:1.34;letter-spacing:-.02em}h1{font-size:clamp(24px,4vw,36px);margin:.4em 0}h2{font-size:21px;margin:1.7em 0 .6em;border-top:1px solid #b6cbd1;padding-top:1.2em}header{color:#086c71;font-size:.82rem;font-weight:bold;letter-spacing:1.4px}p{max-width:65em;margin:.7em 0}a{color:#07666b;text-decoration-thickness:1px;text-underline-offset:3px}code{overflow-wrap:anywhere;font-size:.9em;background:#f2f6f8;padding:2px 4px}small{color:#465e6e;font-size:14px}table{border-collapse:collapse;width:100%;font-size:15px;font-variant-numeric:tabular-nums}th,td{padding:.51em .62em;text-align:right;white-space:nowrap;border-bottom:1px solid #e2eaef}th{background:#e9f3f4;color:#114b55}tr:nth-child(even){background:#f7fafb}tr:hover{background:#fff4da}td:first-child,th:first-child{text-align:left;font-weight:600}.scroll{overflow:auto;margin:1.1em 0}.guide td,.guide th{text-align:left;white-space:normal;vertical-align:top}.guide td:first-child,.guide th:first-child{min-width:150px}.guide td:last-child{max-width:340px}h3{font-size:17px;margin-top:1.3em}.metric{padding:.65em 1em;border-left:3px solid #097879;background:#f3f9f8}nav a{display:inline-block;margin-right:1.2em;font-size:14px}sup{line-height:0} @media print{html,body{padding:0;margin:0;background:white}table{font-size:10pt}h2,h3{break-after:avoid}tr,table{break-inside:avoid}.scroll{overflow:visible}nav{display:none}a{color:inherit}}
</style>
<header>COMPLEX DYNAMICS　 /　 REVISION 3　 /　 Produced by Haoyang Ji</header><h1>Fibonacci Julia 集的数值核查索引</h1>''']
    z.append(f'<nav><a href="{pdf}">英文论文</a><a href="{raw}">完整数值 JSON</a><a href="#fixed">固定阶</a><a href="#large">高阶</a><a href="#sample">轨道统计</a><a href="#source">表格与文件</a></nav>')
    z.append('<p>统一以首次返回 <i>S</i><sub>B</sub> 为时间单位，升一层记 +1，每次返回的位移为 <i>r</i>−2。<i>d</i><sub>ℓ</sub> 是不变概率下的平均值。χ<sub>ℓ</sub> 按深度计算，定义为 lim log(<i>B</i><sub>N</sub>/<i>A</i><sub>N</sub>)/<i>N</i>。两者符号相反。</p>')
    z.append('<small>点击表号前往论文页。'+('日志路径相对于解压后的核查包，建议将此页与 PDF 保持在原目录中。' if external else '可直接打开同一目录下的论文、数据及各项复算日志。')+'</small>')
    z.append('<section id="fixed">'+subsection('01　固定阶的区间检验',page('abhprop','Proposition 25.1')+'　'+refs('excursions','verified','driftcaps')))
    z.append(tb(['ℓ','θ','单元数','有限求和项','最大上端约值','q','dℓ 的严格上界','χℓ 下界'],[[l,v['theta'],f"{v['cells']:,}",f"{v['terms']:,}",format(v['max_display'],'.7f'),v['q'],formula(v['d_upper']),v['theta']] for l,v in D['fixed'].items()]))
    z.append('<p>逐单元先检验严格不等式，再将最大上端舍入到七位小数。由 <i>d</i><sub>ℓ</sub> ≤ log(<i>q</i>)/θ 得到倒数第二列。32 阶另有早期检验 <i>q</i> = 0.98，给出 <i>d</i><sub>32</sub> &lt; −0.202。128 阶在 2,101 个大方格上共用部分求和项。</p>')
    z.append('<h3>在任意深度使用同一组常数</h3><p>对整数 <i>N</i> ≥ 1，<i>A</i><sub>N</sub> &lt; C<sub>A</sub> exp(−θ<i>N</i>)，<i>B</i><sub>N</sub> &gt; c<sub>B</sub>，<i>A</i><sub>N</sub>/<i>B</i><sub>N</sub> &lt; C<sub>R</sub> exp(−θ<i>N</i>)。最后一列列出指定深度的比值上界。</p>')
    z.append(tb(['ℓ','C<sub>A</sub>','c<sub>B</sub>','C<sub>R</sub>','N 与上界'],[[l,v['C_A'],formula(v['c_B']),f"{v['C_R']:,}",'　'.join(n+' → '+c['printed_upper'] for n,c in sorted(v['ratios'].items(),key=lambda p:int(p[0])))] for l,v in D['fixed'].items()]))
    z.append('<p>四阶单独采用 '+page('cor:landrate','Corollary 22.3')+' 和 <a href="https://arxiv.org/pdf/2611.18993v1#page=40">Zhang 的 Proposition 12.1</a>。由 θ₄ = '+D['quartic']['theta']+' 得 χ₄ ≥ −log(θ₄)/4 &gt; 0.00372589。这里查验了已保存的 22 项工作记录，完整的 landing 和 loss 集计算仍引用原文。</p></section>')
    z.append('<section id="large">'+subsection('02　高阶的两个数值结论',page('eq:matrixlower','式 (18.3)')+'　'+page('sec:explicit','§21')+'　'+refs('formerrors','degreechecks','large')))
    z.append('<div class="metric"><b>极限常数</b>　辅助泛函的下界记录为 8.1532905756 ± 1.18 × 10<sup>−11</sup>。将误差逐项向上舍入后得到 8.153289，再取 8.15，推出 C<sub>Fib</sub> ≥ 8.15 − 2π &gt; 1.8668。</div><p class="metric"><b>有限阶比较</b>　取 K = 10<sup>1000</sup>，充分起点 ℓ₀ = 10<sup>1,000,000</sup>。在正文给出的几何包含和密度估计下，保留项 &gt; 8.13，故 <i>d</i><sub>ℓ</sub> / (<i>M</i><sub>ℓ</sub>/<i>c</i><sub>ℓ</sub>) &lt; 2π + 0.01 − 8.13 &lt; −1.83。</p><p>起点来自 §20 的有限阶误差预算。文中没有确定最小起点，也没有用抽样外推中间各阶。</p></section>')
    z.append('<section id="sample">'+subsection('03　五个阶数的轨道统计',refs('orbits','gains','batches','tail')))
    z.append(tb(['ℓ','返回次数','平均位移','标准误','乘 log ℓ 后','缩放标准误','r ≥ 64 占正向贡献'],[[l,f"{v['blocks']:,}",f"{v['drift']:.6f}",f"{v['orbit_se']:.6f}",f"{v['ln_ell_drift']:.6f}",f"{v['ln_ell_se']:.6f}",f"{100*v['tail64_share']:.3f}%"] for l,v in D['samples'].items()]))
    z.append('<p>每阶 600 条轨道。标准误由轨道均值计算，不能控制模型拟合、初值、舍入及未观测尾部的系统偏差。256、512 阶在这里仅有有限轨道估计。每阶有两批原始直方图，合计 3.36 亿次返回。</p>')
    z.append('<h3>512 阶对长升层的敏感性</h3>')
    z.append(tb(['截断 b','r ≥ b 次数','净位移之和','对原均值的贡献','删去后的均值'],[[b,f"{v['count']:,}",f"{v['net']:,}",f"{v['contribution']:.6f}",f"{v['remaining_mean']:.6f}"] for b,v in D['samples']['512']['tails'].items() if int(b)>=32]))
    z.append('<p>每行包含其下各行。<i>r</i> ≥ 64 只出现 271,647 次，却贡献了 0.336597。各行不能相加。另有 32 阶早期实验共 4,000 万次返回，保留在表 A.10，未并入上述统计。</p></section>')
    z.append(subsection('04　统一畸变检验的必要深度',page('prop:depth','Proposition 22.5')+'　'+refs('depth')))
    z.append(tb(['ℓ','ρ 上界 M','a₃/P₊ 下界','m₀=n−1 时 n 至少','γ/P₊ 上界','一般情形 n 至少'],T['depth']))
    z.append('<p>这些是原 landing-area 检验的必要条件。512 阶排除了 <i>n</i> ≤ 269，在 <i>n</i> = 270 能否通过仍未确定。这里的 <i>n</i> 和上面的 excursion 深度 <i>N</i> 对应不同的停止规则。</p>')
    z.append('<section id="source">'+subsection('05　数值表与原始记录','从核查包根目录运行 <code>python3 -B results.py</code> 可重新统计直方图、对照表格、检查数值方向。完整区间重算命令见 README.md。'))
    groups=[('formerrors degreechecks large','误差分项、二次型与起始阶数','functional integer inverse bridge cutoff'),('excursions area driftcaps ratios','两类 excursion 和位移上界','ab32 high160 bridge'),('localinput verified','逆支中心、网格、行检验','order32 ab32 cells high160'),('orbits gains batches tail','两批轨道与长升层','verification/samples/results.csv experiments'),('depth','深度下界与四阶记录','depth quartic'),('searches','预备网格的两次失败记录','verification/high/logs/try28.log verification/high/logs/group72.log'),('legacy interp polynomial','早期实验、插值及有限轨道','previous initial interpolation itineraries')]
    z.append('<div class="guide">'+tb(['表号与页码','内容','相对路径'],[[refs(*a.split()),b,logs(c)] for a,b,c in groups])+'</div>')
    z.append('<small>数值核查范围限于给定输入、区间计算和表格对应。解析证明中的动力系统假设、几何包含、密度收敛和多项式转移仍需数学审阅。</small></section></html>')
    return '\n'.join(z)
Path('NUMERICS.html').write_text(make())
if aux.exists():Path('notes/external.html').write_text(make(True))
