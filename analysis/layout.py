import os
import numpy as np
import matplotlib.transforms as mtransforms
from matplotlib.text import Text
from adjustText import adjust_text


def place_axes(fig, x, y, w, h):
    fw, fh = fig.get_size_inches()
    return fig.add_axes([x / fw, y / fh, w / fw, h / fh])


def after_layout(ax, fn):
    fig = ax.figure.figure
    fig.after_layout = getattr(fig, 'after_layout', []) + [fn]


def finish_layout(fig, freeze=False):
    fig.canvas.draw()
    if freeze:
        fig.set_layout_engine('none')
    for fn in getattr(fig, 'after_layout', []):
        fn()


def spread_labels(ax, labels, x, y, **kwargs):
    for t in labels:
        t.set_in_layout(False)
    after_layout(ax, lambda: adjust_text(labels, x=x, y=y, ax=ax, ensure_inside_axes=True, iter_lim=400,
                                         arrowprops=dict(arrowstyle='-', color='0.4', lw=0.3), **kwargs))


def word_left(fig, text, word):
    renderer = fig.canvas.get_renderer()
    widths = [Text(0, 0, s, fontproperties=text.get_fontproperties(), figure=fig).get_window_extent(renderer).width
              for s in (text.get_text().split('\n')[0], word)]
    return text.get_window_extent(renderer).x0 + widths[0] - widths[1]


def letters_by_ink(fig, rows, columns=(), x=None):
    renderer = fig.canvas.get_renderer()
    pos = {}
    for row in rows:
        top = max(ax.get_tightbbox(renderer).y1 for ax, _ in row) - 2.5 * fig.dpi / 72
        for ax, letter in row:
            if letter:
                left = ax.yaxis.label.get_window_extent(renderer).x0 if ax.axison else ax.get_window_extent(renderer).x0
                pos[letter] = [left, top]
    for column in columns:
        left = min(pos[letter][0] for letter in column)
        for letter in column:
            pos[letter][0] = left
    for letter, left in (x or {}).items():
        pos[letter][0] = left
    for letter, xy in pos.items():
        fig.text(*fig.transFigure.inverted().transform(xy), letter, fontweight='bold', va='bottom', ha='left',
                 fontsize=8)


def letters_above_axes(fig, rows, passes=1):
    texts = {letter: ax.text(0, 0, letter, fontweight='bold', va='bottom', ha='left', fontsize=7,
                             transform=mtransforms.offset_copy(ax.transAxes, fig=fig, y=2, units='points'))
             for row in rows for ax, letter in row}
    axes = [ax for row in rows for ax, _ in row]
    for _ in range(passes):
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        shift = np.median([ax.get_window_extent().x0 - ax.yaxis.label.get_window_extent(renderer).x0
                           for ax in axes if ax.get_ylabel()])
        for row in rows:
            top = max(ax.get_window_extent().y1 for ax, _ in row)
            for ax, letter in row:
                if ax.get_ylabel():
                    left = ax.yaxis.label.get_window_extent(renderer).x0
                elif ax.axison:
                    left = ax.get_window_extent().x0 - shift
                else:
                    left = ax.get_window_extent().x0
                texts[letter].set_position((ax.transAxes.inverted().transform((left, 0))[0],
                                            ax.transAxes.inverted().transform((0, top))[1]))


def save(fig, name, **kwargs):
    os.makedirs('figures', exist_ok=True)
    fig.savefig(os.path.join('figures', name), **kwargs)