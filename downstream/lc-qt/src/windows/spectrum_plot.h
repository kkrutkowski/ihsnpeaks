#pragma once

#include <QFrame>
#include <QPainter>
#include <QPixmap>
#include <QPoint>
#include <QString>
#include <QVector>
#include <cmath>
#include <cstdint>
#include <map>

extern "C" {
#include "lc_period.h"
}

/*
 * SpectrumPlotWidget — line plot of a periodogram (NLL vs frequency) with
 * non-replotting incremental JIT streaming.
 *
 * Rendering uses a persistent offscreen QPixmap (m_canvas) plus a fixed-size
 * O(plotW) pixel-bucket summary (m_buckets) for dense grids (> 8 pts/px):
 *  - During JIT generation, each newly arrived block [begin, begin+count) updates
 *    only its touched buckets/range and draws ONLY that segment onto m_canvas —
 *    already-plotted blocks are never re-scanned or redrawn.
 *  - Rare geometric y-axis headroom bumps rebuild m_canvas in O(plotW) from
 *    m_buckets (never re-scanning the raw nfreq array).
 *  - paintEvent() performs a single O(1) pixmap blit plus lightweight overlays
 *    (cursor line, rubber-band box, progress text).
 *  - Sparse grids (< 0.75 pt/px) render a not-a-knot cubic spline on completion.
 */
class SpectrumPlotWidget : public QFrame {
    Q_OBJECT
public:
    explicit SpectrumPlotWidget(const QString &title, QWidget *parent = nullptr);
    ~SpectrumPlotWidget() override;

    void setData(double fmin, double fstep, const QVector<float> &nll);
    void clearData();
    bool hasData() const { return m_nfreq > 0; }

    /* Live JIT streaming API (called on GUI thread). */
    void beginLiveStream(double fmin, double fstep, uint32_t nfreq, lc_nll_buf_t *liveBuf);
    void appendLiveBlocks(const lc_block_range_t *blocks, uint32_t nblocks);
    void ingestLiveBlocksNoPaint(const lc_block_range_t *blocks, uint32_t nblocks);
    void finishLiveStream(double fmin, double fstep, const QVector<float> &nll);
    void stopLiveStreamKeepPartial(double fmin, double fstep, const QVector<float> &partialNll);
    void cancelLiveStream();
    bool isStreaming() const { return m_streaming; }

    /* Telemetry counters for testing non-replotting behavior. */
    uint64_t liveIncrementalDraws() const { return m_liveIncrementalDraws; }
    uint64_t liveCanvasRebuilds() const { return m_liveCanvasRebuilds; }
    uint64_t livePointsPlotted() const { return m_livePointsPlotted; }

    void setProgressText(const QString &text);

    /* Selected-frequency indicator (thin vertical line); freq < 0 clears it. */
    void setSelectedFrequency(double freq);
    void clearSelectedFrequency() { setSelectedFrequency(-1.0); }

    /* Plot-area padding constants (shared with ZoomedSpectrumWidget). */
    static constexpr int PAD_L = 55;
    static constexpr int PAD_R = 15;
    static constexpr int PAD_T = 28;
    static constexpr int PAD_B = 35;

signals:
    void frequencyClicked(double freq);
    /* Rubber-band selection: frequency range only (NLL axis auto-scales). */
    void rangeSelected(double fMin, double fMax);
    /* Middle mouse button click: peak-find at the clicked frequency. */
    void middleClicked(double freq);

protected:
    void paintEvent(QPaintEvent *event) override;
    void resizeEvent(QResizeEvent *event) override;
    void mousePressEvent(QMouseEvent *event) override;
    void mouseMoveEvent(QMouseEvent *event) override;
    void mouseReleaseEvent(QMouseEvent *event) override;

private:
    struct PlotBucket {
        uint32_t imin = 0;
        uint32_t imax = 0;
        float vmin = 0.0f;
        float vmax = 0.0f;
        bool valid = false;
    };

    QString m_title;
    QString m_progressText;
    double m_fmin = 0.0;
    double m_fstep = 1.0;
    QVector<float> m_nll;
    uint32_t m_nfreq = 0;
    double m_selectedFreq = -1.0;

    /* Streaming / partial state. */
    lc_nll_buf_t *m_liveBuf = nullptr;
    bool m_streaming = false;
    bool m_partialCompleted = false;
    float m_dataYMax = 0.0f;
    float m_axisYMax = 1.0f;

    /* Offscreen persistent canvas + fixed-size O(plotW) bucket summary. */
    QPixmap m_canvas;
    bool m_canvasDirty = true;
    QVector<PlotBucket> m_buckets;
    int m_bucketPlotW = 0;

    /* GUI-thread-only merged intervals [begin, end) of published frequencies. */
    std::map<uint32_t, uint32_t> m_completedIntervals;

    /* Non-replotting telemetry. */
    uint64_t m_liveIncrementalDraws = 0;
    uint64_t m_liveCanvasRebuilds = 0;
    uint64_t m_livePointsPlotted = 0;

    /* Rubber-band selection state. */
    QPoint m_pressPos;
    bool m_hasPress = false;
    bool m_dragging = false;
    QPoint m_dragCurrent;

    double freqAt(uint32_t i) const { return m_fmin + (double)i * m_fstep; }
    double freqAtPixel(int px) const;
    const float *activeDataPtr() const;
    bool useDenseBuckets(int plotW) const;
    void ensureCanvasSurface();
    void drawCanvasBackground(QPainter &painter, int w, int h, int plotW, int plotH, bool emptyState) const;
    void rebuildBucketsFromSource(int plotW);
    void rebuildCanvasFromCache();
    void insertInterval(uint32_t begin, uint32_t end);
    bool isIndexCompleted(uint32_t idx) const;
    void releaseLiveBuf();
};
