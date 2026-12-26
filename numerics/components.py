"""Tables for the component comparisons and figure 3. Run after paired.py."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

OUT=Path(__file__).resolve().parent/'output'
assets=['PAVE','KO','BTC-USD','PPLT','GLD']
def read(name):
    return pd.read_csv(OUT/(name+'.csv'))
def fmt(p):
    return r'$<0.0001$' if p<.0001 else f'{p:.4f}'
def table(key,title,align,head,body,note):
    lines=[r'\begin{table}[!htbp]',r'\centering',r'\caption{'+title+'}',r'\label{tab:'+key+'}',
           r'\footnotesize\setlength{\tabcolsep}{3.8pt}\renewcommand{\arraystretch}{1.13}',
           r'\begin{tabular}{@{}'+align+r'@{}}',r'\toprule',head+r' \\',r'\midrule']
    for row in body:
        lines.append(' & '.join(map(str,row))+r' \\' if isinstance(row,list) else row)
    lines.extend([r'\bottomrule',r'\end{tabular}',r'\pubnote{'+note+'}',r'\end{table}'])
    (OUT/(key+'.tex')).write_text('\n'.join(lines)+'\n')
def interval(z):
    return f'[{z.LowerPct:.2f}, {z.UpperPct:.2f}]'
def make_tables():
    src=read('ablation_by_origin').groupby('Asset').mean(numeric_only=True)*10000
    stats=read('solver_checks').set_index('Asset')
    tests=read('paired_secondary').query('BlockLength == 30').set_index(['Asset','Comparator','Target'])
    screen=read('screen_ranks')
    rows=[[r.ValidationRank,r.Asset,f'{r.ValidationGainPct:.3f}',r.TestRank,
           f'{r.TestGainPct:.3f}','Yes' if r.HistoryMinusSelected>0 else 'No',
           'Yes' if r.InPanel else 'No'] for r in screen.itertuples()]
    table('panel-history','Validation and test rankings within the nine eligible series.','rlrrrcc',
          r'Val. rank & Asset & Val. gain (\%) & Test rank & Test gain (\%) & Beats history & Focal',rows,
          r'Validation ranks descend by percentage improvement in weighted interval score. Test ranks descend by percentage reduction in mean pinball loss. Both use projected unit weights as the reference. Beats history compares test loss against rolling historical quantiles. The final column records inclusion in the detailed analysis. Inputs are rounded results of the earlier screen.')
    methods = ['Path','Terminal','W','Scale','H40','H80']
    geometry = read('geometry_scores').set_index(['Asset','Method'])
    rows = []
    for column, factor, title in [('Pinball',1e4,r'Mean loss $\times 10^4$'),
                                  ('CalibrationMAE',100,'Calibration MAE (percentage points)'),
                                  ('Gamma',1,r'Validation choice $(\gamma,w_{\min})$')]:
        rows.append(r'\multicolumn{7}{l}{\textit{'+title+r'}} \\')
        for asset in assets:
            cells = []
            for name in methods:
                v=geometry.loc[asset,name]
                if column=='Gamma':
                    cells.append('Unit' if v.Gamma==0 else f'{v.Gamma:.1f}, {v.Floor:.2f}')
                else:
                    cells.append(f'{v[column]*factor:.3f}' if column=='Pinball' else f'{v[column]*factor:.2f}')
            rows.append([asset]+cells)
        rows.append(r'\addlinespace[3pt]')
    table('geometry','Depth statistics under a common quantile objective and numerical solver.',
          'lrrrrrr',r'Asset & Path & Terminal & W & Scale & H40 & H80',rows[:-1],
          r'Path and Terminal use ranks. W uses inverse distances to a mean quantile vector. Scale uses log terminal variation. H40 and H80 use shape exponents 0.4 and 0.8. Each column has its own validation choice. Unit means $\gamma=0$. All columns are refits, so the final loss digits can differ from those in Table~\ref{tab:depth-ablation}. Lower loss and smaller mean absolute calibration error are preferable. The five cases were selected after screening.')
    endpoint=read('endpoint_sensitivity').set_index(['Asset','Comparator'])
    rows=[]
    for asset in assets:
        cells=[]
        for method in ['Unweighted','GARCH','Terminal','TerminalTuned','Rolling']:
            v=endpoint.loc[asset,method]
            cells.append(f'[{v.CenteredLower:.2f}, {v.CenteredUpper:.2f}]')
        rows.append([asset]+cells)
    table('endpoint',r'Paired 95\% percentile ranges with the block means recentered ($L=30$).',
          'lrrrrr',r'Asset & Unit & GARCH & Terminal & Retuned & History',rows,
          r'Entries are percentages of the observed comparator loss. The first four columns compare the named method with the fixed path-rank regression. Terminal uses matched settings and Retuned uses separate validation. History compares rolling historical quantiles with rolling path-rank regression. Positive values favor the path-rank regression. The shift corrects unequal endpoint weights in the mean of the resampling distribution. These descriptive ranges omit uncertainty about selection.')
    rows=[]
    for a in assets:
        st=stats.loc[a]
        m=src.loc[a]
        rows.append([a,f'{st.CentralitySpearman:.3f}',f'{m.Unweighted:.4f}',f'{m.Selected:.4f}',f'{m.Terminal:.4f}',f'{m.TerminalTuned:.4f}',f'{st.TerminalGamma:.1f}',f'{st.TerminalMin:.2f}'])
    table('depth-ablation','Path and terminal centrality under a common regression design.','lrrrrrrr',
          r'Asset & $r_s$ & Unit & Path & Terminal & Retuned & $\gamma_T$ & $w_{\min,T}$',rows,
          r'$r_s$ is the full-training Spearman correlation of path and terminal centralities. Losses are mean test pinball losses multiplied by $10^4$. Unit uses equal weights. Terminal uses the path-selected settings. Retuned uses the terminal-specific validation choices in the last two columns. All four use the same joint projection.')
    rows=[]
    for a in assets:
        m=src.loc[a]
        rows.append([a]+[f'{m[k]:.4f}' for k in ['Selected','UpdatedFrozen','Updated','MatchedQRFrozen','MatchedQR','Rolling']])
    table('updating','Fixed and rolling forecasts on the same test origins.','lrrrrrr',
          r'Asset & Full D & Initial D & Rolling D & Initial U & Rolling U & History',rows,
          r'Mean pinball loss multiplied by $10^4$. D and U denote depth-weighted and unweighted projected regression. Full D uses the original outer-training fit. Initial fits hold coefficients from the first eligible 252-path test window fixed. Rolling fits and historical quantiles use the same latest 252 completed paths at every origin. All regressions update the predictors.')
    rows=[]
    for j,(comp,target,title) in enumerate([
            ('Terminal','OriginalSelected','Terminal versus path, common tuning'),
            ('TerminalTuned','OriginalSelected','Terminal versus path, separate tuning'),
            ('Rolling','Updated','Historical quantiles versus rolling depth regression'),
            ('UpdatedFrozen','Updated','Initial versus rolling depth regression')]):
        if j: rows.append(r'\addlinespace[4pt]')
        rows.append(r'\multicolumn{5}{l}{\textit{'+title+r'}} \\')
        for a in assets:
            z=tests.loc[a,comp,target]
            rows.append([a,f'{int(z.TestN)}/{int(z.FullBlocks)}',f'{z.GainPct:.2f}',interval(z),fmt(z.HolmP)])
    table('secondary','Paired loss differences for the depth and updating comparisons.','lrrrr',
          r'Asset & $n/b$ & Gain (\%) & 95\% range (\%) & $p_{\rm Holm}$', rows,
          r'Positive gains favor the second method in each heading. The denominator is the observed mean loss of the first. Intervals use 50,000 paired draws at $L=30$. The entry $n/b$ gives test origins and complete disjoint blocks. Each panel forms a separate exploratory five-asset family. The adjustments do not cover the earlier screen or the collection of panels.')
    q=read('maxima')
    rows=[]
    for kind in ['upper','two']:
        if kind=='two': rows.append(r'\addlinespace[4pt]')
        rows.append(r'\multicolumn{8}{l}{\textit{'+('Upper band, 95' if kind=='upper' else 'Two-sided band, 90')+r'\% target}} \\')
        for a in assets:
            z=q[(q.Band==kind)&(q.Asset==a)].set_index(['Rule','Block'])
            g,m,f=z.loc['Guard',5],z.loc['Maxima',5],z.loc['Maxima',20]
            rows.append([a]+[f'{s.Path*100:.2f}' for s in [g,m,f]]+[f'{s.Size*1000:.3f}' for s in [g,m,f]]+[f'{g.BlockCoverage*100:.1f} / {m.BlockCoverage*100:.1f}'])
    table('maxima','Calibration on individual scores and on disjoint block maxima.','lrrrrrrr',
          r'& \multicolumn{3}{c}{Path coverage (\%)} & \multicolumn{3}{c}{Size $\times 10^3$} & Block coverage (\%) \\ \cmidrule(lr){2-4}\cmidrule(lr){5-7} Asset & Guard & Max 5 & Max 20 & Guard & Max 5 & Max 20 & Guard / Max 5',rows,
          r'Guard applies the archived moving-block threshold ($L=30$) to the common refitted surface. Max 5 and Max 20 use consecutive blocks of five and twenty scores. Size is mean upper boundary or mean width. The last column requires every path in a five-origin block to be covered. Final partial blocks are included. For 20-origin upper bands the rank is capped at 14 for the exchange-traded series. Rounding and numerical refitting can affect the last digits of size.')
    rows=[]
    for a in assets:
        z=q[(q.Rule=='Guard')&(q.Block==5)&(q.Asset==a)].set_index('Band')
        h=z.loc['two']
        rows.append([a,f'{h.FirstN}',h.FirstEnd,h.SecondStart]+[f'{100*z.loc[b,k]/h.FirstN:.2f}' for b in ['two','upper'] for k in ['FirstHit','SecondHit']])
    table('halves','Simultaneous path coverage in consecutive halves of the test period.','lrllrrrr',
          r'& & & & \multicolumn{2}{c}{Two-sided (\%)} & \multicolumn{2}{c}{Upper (\%)} \\ \cmidrule(lr){5-6}\cmidrule(lr){7-8} Asset & Half $n$ & End of first & Start of second & First & Second & First & Second',rows,
          r'Each half contains the indicated number of origins. Both halves use the same training fit and calibration threshold. The split concerns forecast dates. Outcomes overlap across the split, so these are descriptive windows.')
def figure(base):
    d=pd.read_csv(base/'tables_csv'/'r1_distributional_benchmark_metrics.csv')
    x=read('ablation_by_origin').groupby('Asset').mean(numeric_only=True)
    rows=[]
    for a in assets:
        v=x.loc[a]
        g=d[(d.Asset==a)&(d.Method=='Student-t GARCH(1,1)')].iloc[0].MeanPinball
        rows.append([v.Unweighted,v.Selected,g,v.MatchedQR,v.Updated,v.Rolling])
    d=pd.DataFrame(np.array(rows)*1e4,index=assets,columns=['U','D','G','RU','RD','H'])
    d.to_csv(OUT/'figure3_data.csv')
    plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'font.size':9,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#b3bec6'})
    colors=['#617887','#006f78','#B46A3B','#97ADB9','#399a94','#493968']
    names=['Unweighted regression','Depth regression','Student-t GARCH','Rolling unweighted','Rolling depth','Rolling historical quantiles']
    fig,axs=plt.subplots(3,2,figsize=(7.4,5.95))
    for ax,a in zip(axs.flat,assets):
        v=d.loc[a].to_numpy()
        loc=[0,1,2,3.45,4.45,5.45]
        ax.bar(loc,v,width=.78,color=colors)
        ax.set_xticks(loc,d.columns)
        ax.set_title(a,weight='bold',pad=4,fontsize=10)
        ax.set_axisbelow(True)
        ax.grid(axis='y',lw=.55,color='#e2e8ed')
        ax.tick_params(length=0,pad=3,labelsize=8)
        ax.axvline(2.725,color='#adbac2',linestyle=':',linewidth=.9)
        ax.set_ylim(0,max(v)*1.28)
        for pos,height in zip(loc,v):
            ax.text(pos,height+max(v)*.032,f'{height:.2f}',fontsize=7.5,ha='center')
    axs.flat[-1].axis('off')
    axs.flat[-1].legend(handles=[Patch(color=c,label=k+'   '+n) for k,n,c in zip(d.columns,names,colors)],
                        frameon=False,loc='center left',fontsize=8.3,handlelength=1.1)
    fig.subplots_adjust(wspace=.27,hspace=.48,left=.10,right=.99,top=.95,bottom=.05)
    fig.supylabel('Mean test pinball loss (×10⁴)',x=.01,fontsize=10)
    fig.savefig(OUT/'fig03_distributional_benchmark.pdf',bbox_inches='tight',pad_inches=.06)
    plt.close(fig)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('analysis',type=Path)
    make_tables()
    figure(parser.parse_args().analysis)
