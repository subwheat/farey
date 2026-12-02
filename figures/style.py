"""A single monochrome, print-safe style. Text is embedded, not rasterized."""
import logging
logging.getLogger("fontTools.ttLib.tables._h_e_a_d").setLevel(logging.ERROR)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from pathlib import Path

def configure():
    # The TrueType Computer Modern Roman bundled with matplotlib matches Latin
    # Modern's lineage. Avoid OTF/CFF embeddings mislabeled by some PDF readers.
    fonts = Path(matplotlib.get_data_path()) / 'fonts' / 'ttf'
    for p in fonts.glob('STIX*.ttf'):
        font_manager.fontManager.addfont(str(p))
    font_manager.fontManager.addfont(str(fonts / 'cmr10.ttf'))
    serif=['cmr10','STIXGeneral','DejaVu Serif']
    matplotlib.rcParams.update({'font.family':'serif','font.serif':serif,'mathtext.fontset':'cm','font.size':9,'axes.labelsize':9,'axes.titlesize':10,'axes.linewidth':.65,'axes.spines.top':False,'axes.spines.right':False,'legend.fontsize':8,'legend.frameon':False,'xtick.labelsize':8,'ytick.labelsize':8,'lines.linewidth':1.1,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white','figure.facecolor':'white','axes.unicode_minus':False,'axes.formatter.use_mathtext':True,'hatch.linewidth':.5})

OUT=Path(__file__).resolve().parent/'out'
def save(fig,stem):
    OUT.mkdir(exist_ok=True)
    import datetime
    fig.savefig(OUT/(stem+'.pdf'),bbox_inches='tight',pad_inches=.05,metadata={'Creator':'farey-crossings / matplotlib','CreationDate':datetime.datetime(2026,12,2,tzinfo=datetime.timezone.utc),'ModDate':datetime.datetime(2026,12,2,tzinfo=datetime.timezone.utc)})
    fig.savefig(OUT/(stem+'.png'),dpi=180,bbox_inches='tight',pad_inches=.05)
    plt.close(fig)
    print(stem,flush=True)
