"""Draw a ranked RNA-seq gene list and the deletion on one genomic axis."""
from io import BytesIO

from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter, MaxNLocator
from viewer_style import REF, ALT, GRID, INK, MUTED, BAND, variant_label


def threshold_png(genes, chromosome, deletion, threshold, total, variant_type, condition_label):
    """genes contains exactly the passing rows, joined to 1-based closed loci."""
    kind = variant_label(variant_type)
    left, right = deletion
    n = len(genes)
    fig = Figure(figsize=(13,2.7+.54*n), dpi=160, facecolor="white")
    font = {"fontfamily":"DejaVu Sans"}
    fig.text(.036,.91,"RNA-seq · Genes above threshold",fontsize=12,color=INK,**font)
    interval = (f"{chromosome}:{left:,}   ·   insertion breakpoint" if variant_type=="挿入点" else
                f"{chromosome}:{left:,}–{right:,}   ·   {right-left+1:,} bp {kind.lower()}")
    fig.text(.036,.835,f"{interval}"
             f"   ·   {condition_label} (observed)   ·   |LFC| ≥ {threshold:g}   ·   {n} of {total} genes",
             fontsize=9,color=MUTED,**font)
    bottom, top = .235,.73
    ax = fig.add_axes([.49,bottom,.47,top-bottom])
    info = fig.add_axes([.036,bottom,.435,top-bottom])
    info.set_xlim(0,1)
    info.set_axis_off()
    lower = min(left-.5,genes.start1.min()-.5)
    upper = max(right+.5,genes.end1.max()+.5)
    pad = (upper-lower)*.045
    ax.set_xlim(lower-pad,upper+pad)
    for panel in (ax,info):
        panel.set_ylim(-.62,n+.42)
    ax.axvspan(left-.5,right+.5,color=BAND,lw=0)
    ax.vlines([left-.5,right+.5],-.62,n,colors="#A7B9D1",linewidth=.75,linestyles="--")
    ax.plot([left-.5,right+.5],[n,n],color=ALT,lw=4,solid_capstyle="butt")
    ax.text((left+right)/2,n+.13,kind,ha="center",va="bottom",fontsize=9,color=INK,**font)
    for x,heading,align in [(0,"Rank","left"),(.12,"Gene","left"),(.75,"RNA-seq LFC","right"),(.99,"Overlap (bp)","right")]:
        info.text(x,n,heading,ha=align,va="center",fontsize=10,color=MUTED,**font)
    for index,gene in enumerate(genes.itertuples()):
        y=n-1-index
        overlap=0 if variant_type=="挿入点" else max(0,min(right,gene.end1)-max(left,gene.start1)+1)
        for panel in (info,ax):
            panel.axhline(y+.52,color=GRID,lw=.7,zorder=1)
        for x,label,align in [(0,str(int(gene.rna_rank)),"left"),(.12,gene.gene_name,"left"),
                              (.75,f"{gene.rna_lfc:+.5f}","right"),(.99,f"{overlap:,}","right")]:
            info.text(x,y,label,va="center",ha=align,color=INK,fontsize=11,**font)
        ax.plot([gene.start1-.5,gene.end1+.5],[y,y],color=REF,lw=3.5,solid_capstyle="butt")
        forward = gene.strand=="+"
        ax.plot(gene.end1 if forward else gene.start1,y,marker=">" if forward else "<",
                color=REF,markersize=7)
    ax.set_yticks([])
    ax.spines[["top","left","right"]].set_visible(False)
    ax.spines["bottom"].set_color("#CFD3DB")
    ax.tick_params(axis="x",colors=MUTED,labelsize=9)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:,.0f}"))
    ax.set_xlabel(f"{chromosome}   ·   GRCh38 (bp, 1-based)",fontsize=9,color=MUTED,labelpad=7)
    fig.text(.036,.055,"Ranked by absolute LFC. Arrows show transcription direction. Gene spans: GENCODE v46.",
             fontsize=8,color=MUTED,**font)
    out = BytesIO()
    fig.savefig(out,format="png",dpi=160)
    return out.getvalue()
