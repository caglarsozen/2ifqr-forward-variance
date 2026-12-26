"""Generate all Appendix G tables and the figure for the nine-case extension."""
from pathlib import Path
import numpy as np
import pandas as pd
from download import ASSETS

OUT = Path(__file__).resolve().parent / 'results'
BREAK = r' \\'
DEPTH = ['Path','Terminal','W','Scale','H40','H80']
BENCH = ['Path','Unit','GARCH','History','RollPath','RollUnit']


def table(key,caption,cols,rows,note):
    lines = [r'\begin{table}[!htbp]',r'\centering',
             r'\caption{'+caption+'}',r'\label{tab:'+key+'}',
             r'\small\setlength{\tabcolsep}{4.2pt}\renewcommand{\arraystretch}{1.05}',
             r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l'+'r'*cols+'@{}}',
             r'\toprule'] + rows + [
             r'\bottomrule',r'\end{tabular*}',r'\pubnote{'+note+'}',r'\end{table}']
    (OUT/(key+'.tex')).write_text('\n'.join(lines)+'\n')


def block(title, width):
    return r'\multicolumn{'+str(width)+r'}{l}{\textit{'+title+'}}'+BREAK


def surface_tables(loss,calibration):
    rows = ['Asset & Path & Terminal & W & Scale & H40 & H80'+BREAK,r'\midrule']
    for label,period in [('Earlier evaluation, 2023--2024','Earlier'),('Later evaluation, 2025','2025')]:
        if period=='2025':
            rows.append(r'\midrule')
        rows.append(block(label,7))
        for i,a in enumerate(ASSETS):
            if i==5:
                rows.append(r'\addlinespace[3pt]')
            v = loss.loc[(period,a),DEPTH]*1e4
            rows.append(a+' & '+' & '.join(f'{x:.4f}' for x in v)+BREAK)
    table('nine-depth','Six depth rules for all nine candidates. Mean pinball loss in units of $10^{-4}$.',
          6,rows,r'Each column uses its own inner validation choice from the original training window. The definitions follow Table~\ref{tab:geometry}. The first five rows of each panel are the focal cases. All inputs in this table come from one new price snapshot. An exponent of zero gives the unit-weight fit, which can produce ties across columns.')
    rows=['Asset & Path & Unit & GARCH & History & Roll P & Roll U'+BREAK,r'\midrule']
    for label,frame,scale in [('Mean pinball loss in units of $10^{-4}$',loss,1e4),
                              ('Mean absolute calibration error',calibration,1)]:
        if scale==1:
            rows.append(r'\midrule')
        rows.append(block(label,7))
        for i,a in enumerate(ASSETS):
            if i==5:
                rows.append(r'\addlinespace[3pt]')
            v = frame.loc[('2025',a),BENCH]*scale
            rows.append(a+' & '+' & '.join(f'{x:.4f}' for x in v)+BREAK)
    table('nine-bench','Forecast accuracy and quantile calibration in 2025.',6,rows,
          r'Path and Unit use fixed coefficients. Student-$t$ GARCH updates its conditional variance using fixed parameters and 20,000 simulated paths at each origin. History, Roll P and Roll U use the last 252 completed paths for historical quantiles, path-weighted regression and unit-weight regression, respectively. All three exclude paths ending on the forecast date.')


def ranges_table():
    d = pd.read_csv(OUT/'ranges.csv')
    rows = ['Comparison & Days & All nine & Lower & Upper & Five & Four'+BREAK,r'\midrule']
    for i,(target,benchmark,label) in enumerate([
            ('Path','Terminal','Path vs. Terminal'),
            ('Path','TerminalCommon','Path vs. fixed T'),
            ('Path','W','Path vs. W'), ('Path','Scale','Path vs. Scale'),
            ('Path','H40','Path vs. H40'), ('Path','H80','Path vs. H80'),
            ('Path','Unit','Path vs. Unit'),
            ('Path','History','Path vs. History'),('RollPath','History','Roll P vs. History')]):
        lengths = [45,30,60,90] if i==0 else [45]
        if i in (1,6):
            rows.append(r'\midrule')
        for length in lengths:
            part = d[(d.Target==target)&(d.Reference==benchmark)&(d.Length==length)].set_index('Group')
            all9 = part.loc['All']
            v = [all9.Mean,all9.Lower,all9.Upper,part.loc['Five','Mean'],part.loc['Four','Mean']]
            rows.append(label+' & '+str(length)+' & '+' & '.join(f'{x:.2f}' for x in v)+BREAK)
    table('nine-ranges','Equal-weight mean loss reductions and paired ranges in 2025 (\\%).',
          6,rows,r'Positive values favor the first method. Days denotes the calendar block length. Lower and Upper are the 2.5th and 97.5th percentiles across resamples of all nine series. Five and Four refer to the focal and remaining candidates. Fixed T uses terminal ranks with the Path weight parameters. Only the first row is primary. The other ranges are descriptive and unadjusted for multiplicity.')


def band_table():
    bands = pd.read_csv(OUT/'bands.csv')
    d = bands[bands.Period=='2025'].set_index(['Asset','Band','Method'])
    rows=[r'& \multicolumn{2}{c}{Guard} & \multicolumn{2}{c}{Max 5} & \multicolumn{2}{c}{Max 20}'+BREAK,
          r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}',
          'Asset & Cov. & Size & Cov. & Size & Cov. & Size'+BREAK,r'\midrule']
    for band,label in [('Two',r'Two-sided band, 90\% target'),('Upper',r'Upper band, 95\% target')]:
        if band=='Upper':
            rows.append(r'\midrule')
        rows.append(block(label,7))
        for i,a in enumerate(ASSETS):
            if i==5:
                rows.append(r'\addlinespace[3pt]')
            values = []
            for rule in ['Guard','Max5','Max20']:
                row = d.loc[(a,band,rule)]
                values.extend([f'{100*row.Coverage:.2f}',f'{1000*row.Size:.3f}'])
            rows.append(a+' & '+' & '.join(values)+BREAK)
    rows.extend([r'\midrule', block(r'Number of series with at least 90\% two-sided coverage',7)])
    for column,label in [('Coverage','Individual paths'),('Groups5','Five-origin groups'),('Groups20','Twenty-origin groups')]:
        counts=[]
        for rule in ('Guard','Max5','Max20'):
            subset=bands[(bands.Period=='2025') & (bands.Method==rule) & (bands.Band=='Two')]
            count=int((subset[column] >= .9).sum())
            counts.append(r'\multicolumn{2}{c}{'+str(count)+'/9}')
        rows.append(label+' & '+' & '.join(counts)+BREAK)
    table('nine-bands','Simultaneous coverage and band size in 2025.',6,rows,
          r'Cov. gives the percentage of origins at which the band contains the entire path. Size denotes mean width or mean upper boundary in units of $10^{-3}$. Max 5 and Max 20 refer to maxima over calibration groups of five and twenty origins, respectively. The last panel counts a group as covered only when every path in it is covered. Groups start with the first test origin and include the final partial group. Thresholds were fixed before evaluation.')


def plot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
    gains = pd.read_csv(OUT/'contrasts.csv')
    fig,axes = plt.subplots(1,2,figsize=(7.4,3.98),sharey=True)
    fig.subplots_adjust(left=.105,right=.985,top=.915,bottom=.255,wspace=.10)
    for ax,ref,title in zip(axes,['Unit','Terminal'],['Against unit weights','Against terminal ranks']):
        part = gains[(gains.Reference==ref)&(gains.Target=='Path')]
        data = part.pivot(index='Asset',columns='Period',values='Gain').loc[ASSETS]
        ys = np.arange(9)
        ax.axhspan(4.5,8.5,color='#f2f5f6',zorder=0)
        ax.axvline(0,lw=.9,ls='--',color='#465660',zorder=1)
        ax.hlines(ys,data.Earlier,data['2025'],color='#9aaab2',lw=1.2,zorder=2)
        ax.scatter(data.Earlier,ys,s=38,marker='o',edgecolor='#9e571d',facecolor='white',linewidths=1.5,zorder=3)
        ax.scatter(data['2025'],ys,s=27,marker='D',color='#006f78',zorder=4)
        ax.set_yticks(ys,ASSETS)
        ax.set_ylim(8.55,-.55)
        ax.set_title(title,fontsize=11,fontweight='bold',pad=7)
        ax.tick_params(axis='both',length=0,pad=5,labelsize=9)
        ax.spines[:].set_visible(False)
        ax.margins(x=.10)
        ax.grid(axis='x',color='#e2e6e8',lw=.55)
        ax.set_axisbelow(True)
    handles=[Line2D([],[],marker='o',markeredgewidth=1.5,mfc='white',ls='',color='#9e571d',label='2023–2024'),
             Line2D([],[],marker='D',ls='',color='#006f78',label='2025',ms=5.5)]
    fig.supxlabel('Reduction in mean pinball loss (%)',y=.106,fontsize=10)
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,-.007),frameon=False,ncols=2,fontsize=9)
    fig.savefig(OUT/'fig14_nine.pdf',bbox_inches='tight',pad_inches=.04)
    plt.close(fig)


if __name__=='__main__':
    models = pd.read_csv(OUT/'scores.csv')
    garch = pd.read_csv(OUT/'garch_validation.csv').assign(Method='GARCH')
    merged = pd.concat([models,garch],ignore_index=True)
    def summary(metric):
        return merged.pivot(index=['Period','Asset'],columns='Method',values=metric).sort_index()
    surface_tables(summary('MeanPinball'),summary('CalibrationMAE'))
    ranges_table()
    band_table()
    plot()

