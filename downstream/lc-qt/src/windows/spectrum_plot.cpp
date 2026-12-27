#include "spectrum_plot.h"

#include <QFont>
#include <QMouseEvent>
#include <QPaintEvent>
#include <QPen>
#include <QResizeEvent>
#include <algorithm>
#include <cmath>

namespace {

constexpr double OVERZOOM_POINTS_PER_PIXEL = 0.75;
constexpr double SPLINE_SAMPLES_PER_PIXEL = 6.0;
constexpr int SPLINE_MARGIN_POINTS = 6;
constexpr int POINTS_PER_PIXEL_BUDGET = 8;
constexpr int DRAG_THRESHOLD_PX = 5; /* click vs. rubber-band drag discrimination */
constexpr float LIVE_Y_HEADROOM = 1.15f;
constexpr float LIVE_Y_GROWTH = 1.25f;
constexpr float FINAL_Y_MARGIN = 1.05f;

/* Not-a-knot cubic spline second derivatives M for strictly increasing xs (N >= 3). */
QVector<double> splineMoments(const QVector<double> &xs, const QVector<double> &ys) {
    const int N = xs.size();
    QVector<double> M(N, 0.0);
    if (N < 3) return M;
    const int n = N - 1;
    QVector<double> h(n);
    for (int i = 0; i < n; ++i) h[i] = xs[i + 1] - xs[i];

    const int m = n - 1;
    if (m <= 0) return M;
    QVector<double> a(m), b(m), c(m), d(m);
    for (int i = 1; i <= n - 1; ++i) {
        int k = i - 1;
        double mu = h[i - 1] / (h[i - 1] + h[i]);
        double lam = 1.0 - mu;
        a[k] = mu;
        b[k] = 2.0;
        c[k] = lam;
        d[k] = 6.0 * ((ys[i + 1] - ys[i]) / h[i] - (ys[i] - ys[i - 1]) / h[i - 1]) / (h[i - 1] + h[i]);
    }
    {
        double h0 = h[0], h1 = h[1];
        b[0] += a[0] * (h0 + h1) / h1;
        c[0] -= a[0] * h0 / h1;
        a[0] = 0.0;
    }
    {
        double hn2 = h[n - 2], hn1 = h[n - 1];
        b[m - 1] += c[m - 1] * (hn2 + hn1) / hn2;
        a[m - 1] -= c[m - 1] * hn1 / hn2;
        c[m - 1] = 0.0;
    }
    for (int k = 1; k < m; ++k) {
        double w = a[k] / b[k - 1];
        b[k] -= w * c[k - 1];
        d[k] -= w * d[k - 1];
    }
    QVector<double> Mi(m);
    Mi[m - 1] = d[m - 1] / b[m - 1];
    for (int k = m - 2; k >= 0; --k) Mi[k] = (d[k] - c[k] * Mi[k + 1]) / b[k];
    for (int k = 0; k < m; ++k) M[k + 1] = Mi[k];
    M[0] = ((h[0] + h[1]) * M[1] - h[0] * M[2]) / h[1];
    M[n] = ((h[n - 2] + h[n - 1]) * M[n - 1] - h[n - 1] * M[n - 2]) / h[n - 2];
    return M;
}

double splineEval(const QVector<double> &xs, const QVector<double> &ys, const QVector<double> &M, double xp, int &seg) {
    const int N = xs.size();
    if (xp <= xs[0]) return ys[0];
    if (xp >= xs[N - 1]) return ys[N - 1];
    while (seg < N - 2 && xp > xs[seg + 1]) ++seg;
    while (seg > 0 && xp < xs[seg]) --seg;
    double h = xs[seg + 1] - xs[seg];
    if (h <= 0.0) return ys[seg];
    double A = (xs[seg + 1] - xp) / h;
    double B = (xp - xs[seg]) / h;
    return A * ys[seg] + B * ys[seg + 1] + ((A * A * A - A) * M[seg] + (B * B * B - B) * M[seg + 1]) * (h * h) / 6.0;
}

inline uint32_t bucketStartIdx(int bkt, double bucketSize) {
    return (uint32_t)((double)bkt * bucketSize);
}

inline uint32_t bucketEndIdx(int bkt, double bucketSize, uint32_t nfreq) {
    uint32_t e = (uint32_t)((double)(bkt + 1) * bucketSize);
    return e > nfreq ? nfreq : e;
}

} // namespace

SpectrumPlotWidget::SpectrumPlotWidget(const QString &title, QWidget *parent) : QFrame(parent), m_title(title) {
    setFrameStyle(QFrame::StyledPanel | QFrame::Sunken);
    setMinimumHeight(150);
    setStyleSheet("background-color: #1a1a1f; border: 1px solid #32323d; border-radius: 4px;");
}

SpectrumPlotWidget::~SpectrumPlotWidget() {
    releaseLiveBuf();
}

void SpectrumPlotWidget::releaseLiveBuf() {
    if (m_liveBuf) {
        lc_nll_buf_release(m_liveBuf);
        m_liveBuf = nullptr;
    }
}

const float *SpectrumPlotWidget::activeDataPtr() const {
    if (m_streaming && m_liveBuf) return lc_nll_buf_data(m_liveBuf);
    return m_nll.isEmpty() ? nullptr : m_nll.constData();
}

bool SpectrumPlotWidget::useDenseBuckets(int plotW) const {
    if (plotW <= 0 || m_nfreq == 0U) return false;
    return ((double)m_nfreq / (double)plotW) > (double)POINTS_PER_PIXEL_BUDGET;
}

void SpectrumPlotWidget::insertInterval(uint32_t begin, uint32_t end) {
    if (begin >= end) return;
    auto it = m_completedIntervals.lower_bound(begin);
    if (it != m_completedIntervals.begin()) {
        auto prev = std::prev(it);
        if (prev->second >= begin) {
            begin = prev->first;
            if (prev->second > end) end = prev->second;
            it = m_completedIntervals.erase(prev);
        }
    }
    while (it != m_completedIntervals.end() && it->first <= end) {
        if (it->second > end) end = it->second;
        it = m_completedIntervals.erase(it);
    }
    m_completedIntervals.emplace(begin, end);
}

bool SpectrumPlotWidget::isIndexCompleted(uint32_t idx) const {
    if (m_completedIntervals.empty()) return false;
    auto it = m_completedIntervals.upper_bound(idx);
    if (it == m_completedIntervals.begin()) return false;
    --it;
    return idx >= it->first && idx < it->second;
}

void SpectrumPlotWidget::setProgressText(const QString &text) {
    if (m_progressText != text) {
        m_progressText = text;
        update();
    }
}

void SpectrumPlotWidget::setData(double fmin, double fstep, const QVector<float> &nll) {
    releaseLiveBuf();
    m_streaming = false;
    m_partialCompleted = false;
    m_fmin = fmin;
    m_fstep = fstep > 0.0 ? fstep : 1.0;
    m_nll = nll;
    m_nfreq = (uint32_t)nll.size();
    m_completedIntervals.clear();
    if (m_nfreq > 0U) m_completedIntervals.emplace(0U, m_nfreq);

    float yMax = 0.0f;
    for (uint32_t i = 0; i < m_nfreq; ++i) {
        if (std::isfinite(m_nll[i]) && m_nll[i] > yMax) yMax = m_nll[i];
    }
    m_dataYMax = yMax;
    m_axisYMax = (yMax > 0.0f ? yMax : 1.0f) * FINAL_Y_MARGIN;

    int plotW = width() - PAD_L - PAD_R;
    rebuildBucketsFromSource(plotW);
    m_canvasDirty = true;
    update();
}

void SpectrumPlotWidget::clearData() {
    releaseLiveBuf();
    m_streaming = false;
    m_partialCompleted = false;
    m_nll.clear();
    m_nfreq = 0U;
    m_selectedFreq = -1.0;
    m_dataYMax = 0.0f;
    m_axisYMax = 1.0f;
    m_buckets.clear();
    m_bucketPlotW = 0;
    m_completedIntervals.clear();
    m_canvasDirty = true;
    update();
}

void SpectrumPlotWidget::beginLiveStream(double fmin, double fstep, uint32_t nfreq, lc_nll_buf_t *liveBuf) {
    releaseLiveBuf();
    if (liveBuf) {
        lc_nll_buf_retain(liveBuf);
        m_liveBuf = liveBuf;
    }
    m_streaming = true;
    m_partialCompleted = false;
    m_fmin = fmin;
    m_fstep = fstep > 0.0 ? fstep : 1.0;
    m_nfreq = nfreq;
    m_nll.clear();
    m_selectedFreq = -1.0;
    m_hasPress = false;
    m_dragging = false;
    m_dataYMax = 0.0f;
    m_axisYMax = 1.0f;
    m_completedIntervals.clear();
    m_liveIncrementalDraws = 0;
    m_liveCanvasRebuilds = 0;
    m_livePointsPlotted = 0;

    int plotW = width() - PAD_L - PAD_R;
    m_buckets.clear();
    m_bucketPlotW = 0;
    if (useDenseBuckets(plotW)) {
        int totalBuckets = std::max(1, (POINTS_PER_PIXEL_BUDGET / 2) * plotW);
        m_buckets.resize(totalBuckets);
        m_bucketPlotW = plotW;
    }

    int plotH = height() - PAD_T - PAD_B;
    if (plotW > 0 && plotH > 0) {
        ensureCanvasSurface();
        QPainter painter(&m_canvas);
        drawCanvasBackground(painter, width(), height(), plotW, plotH, m_nfreq == 0U);
        m_canvasDirty = false;
    } else {
        m_canvasDirty = true;
    }
    update();
}

void SpectrumPlotWidget::appendLiveBlocks(const lc_block_range_t *blocks, uint32_t nblocks) {
    if (!m_streaming || !m_liveBuf || !blocks || nblocks == 0U || m_nfreq == 0U) return;
    const float *data = lc_nll_buf_data(m_liveBuf);
    if (!data) return;

    int w = width();
    int h = height();
    int plotW = w - PAD_L - PAD_R;
    int plotH = h - PAD_T - PAD_B;
    const bool dense = useDenseBuckets(plotW);

    if (dense && m_bucketPlotW != plotW) {
        rebuildBucketsFromSource(plotW);
        m_canvasDirty = true;
    }

    /* Pass A: scan ONLY the newly arrived frequencies to update max & touched buckets. */
    float batchMax = m_dataYMax;
    const int totalBuckets = m_buckets.size();
    const double bucketSize = (dense && totalBuckets > 0) ? ((double)m_nfreq / (double)totalBuckets) : 1.0;

    struct BlockBuckets {
        int b0;
        int b1;
    };
    QVector<BlockBuckets> touched;
    if (dense) touched.reserve((int)nblocks);

    for (uint32_t bi = 0; bi < nblocks; ++bi) {
        uint32_t begin = blocks[bi].begin;
        uint32_t count = blocks[bi].count;
        if (count == 0U || begin >= m_nfreq) {
            if (dense) touched.append({-1, -1});
            continue;
        }
        uint32_t end = begin + count;
        if (end > m_nfreq) end = m_nfreq;

        for (uint32_t i = begin; i < end; ++i) {
            float v = data[i];
            if (v > batchMax) batchMax = v;
        }

        if (dense && totalBuckets > 0) {
            int b0 = std::clamp((int)std::floor((double)begin / bucketSize), 0, totalBuckets - 1);
            while (b0 > 0 && bucketEndIdx(b0 - 1, bucketSize, m_nfreq) > begin) --b0;
            int b1 = std::clamp((int)std::floor((double)(end - 1U) / bucketSize), 0, totalBuckets - 1);
            while (b1 + 1 < totalBuckets && bucketStartIdx(b1 + 1, bucketSize) < end) ++b1;

            for (int bkt = b0; bkt <= b1; ++bkt) {
                uint32_t i0 = std::max(begin, bucketStartIdx(bkt, bucketSize));
                uint32_t i1 = std::min(end, bucketEndIdx(bkt, bucketSize, m_nfreq));
                if (i0 >= i1) continue;
                PlotBucket &pb = m_buckets[bkt];
                for (uint32_t i = i0; i < i1; ++i) {
                    float v = data[i];
                    if (!pb.valid) {
                        pb.valid = true;
                        pb.imin = i;
                        pb.imax = i;
                        pb.vmin = v;
                        pb.vmax = v;
                    } else {
                        if (v < pb.vmin) {
                            pb.vmin = v;
                            pb.imin = i;
                        }
                        if (v > pb.vmax) {
                            pb.vmax = v;
                            pb.imax = i;
                        }
                    }
                }
            }
            touched.append({b0, b1});
        }
    }

    /* Check whether y-axis headroom needs to grow (geometric growth -> O(log Y) rebuilds). */
    bool needRescale = false;
    if (m_dataYMax == 0.0f && batchMax > 0.0f) {
        m_dataYMax = batchMax;
        m_axisYMax = batchMax * LIVE_Y_HEADROOM;
        needRescale = true;
    } else if (batchMax > m_axisYMax) {
        m_dataYMax = batchMax;
        m_axisYMax = std::max(batchMax * LIVE_Y_HEADROOM, m_axisYMax * LIVE_Y_GROWTH);
        needRescale = true;
    } else if (batchMax > m_dataYMax) {
        m_dataYMax = batchMax;
    }

    if (plotW <= 0 || plotH <= 0) {
        for (uint32_t bi = 0; bi < nblocks; ++bi) {
            uint32_t begin = blocks[bi].begin;
            uint32_t end = std::min(m_nfreq, begin + blocks[bi].count);
            insertInterval(begin, end);
        }
        m_canvasDirty = true;
        return;
    }

    const qreal dpr = devicePixelRatioF();
    const QSize wantSize(std::max(1, (int)std::round(w * dpr)), std::max(1, (int)std::round(h * dpr)));
    if (m_canvasDirty || needRescale || m_canvas.isNull() || m_canvas.size() != wantSize) {
        for (uint32_t bi = 0; bi < nblocks; ++bi) {
            uint32_t begin = blocks[bi].begin;
            uint32_t end = std::min(m_nfreq, begin + blocks[bi].count);
            insertInterval(begin, end);
        }
        rebuildCanvasFromCache();
        ++m_liveCanvasRebuilds;
        update();
        return;
    }

    /* Fast incremental path: draw ONLY newly arrived blocks onto persistent m_canvas! */
    double xMin = freqAt(0U);
    double xMax = freqAt(m_nfreq - 1U);
    double xSpan = xMax - xMin;
    if (xSpan < 1e-12) xSpan = 1.0;
    float ySpan = m_axisYMax > 0.0f ? m_axisYMax : 1.0f;

    auto toPx = [&](uint32_t idx, float val) {
        double px = PAD_L + (((double)idx * m_fstep) / xSpan) * plotW;
        double py = PAD_T + plotH - ((double)val / (double)ySpan) * plotH;
        return QPointF(px, py);
    };

    QPainter painter(&m_canvas);
    painter.setRenderHint(QPainter::Antialiasing);
    painter.setClipRect(QRect(PAD_L, PAD_T, plotW, plotH));
    painter.setPen(QPen(QColor(59, 130, 246), 1.2));
    painter.setBrush(Qt::NoBrush);

    QVector<QPointF> poly;

    if (dense && totalBuckets > 0) {
        /* Merge touched [b0, b1] bucket spans across the batch so burst arrivals in one
         * timer tick issue minimal coalesced drawPolyline calls without redrawing shared
         * boundary buckets twice. */
        QVector<BlockBuckets> merged;
        merged.reserve(touched.size());
        for (uint32_t bi = 0; bi < nblocks; ++bi) {
            uint32_t begin = blocks[bi].begin;
            uint32_t end = std::min(m_nfreq, begin + blocks[bi].count);
            insertInterval(begin, end);
            const BlockBuckets &bb = touched[(int)bi];
            if (bb.b0 >= 0 && bb.b1 >= bb.b0) merged.append(bb);
        }
        std::sort(merged.begin(), merged.end(), [](const BlockBuckets &a, const BlockBuckets &b) {
            return a.b0 < b.b0;
        });

        int runIdx = 0;
        while (runIdx < merged.size()) {
            int b0 = merged[runIdx].b0;
            int b1 = merged[runIdx].b1;
            ++runIdx;
            while (runIdx < merged.size() && merged[runIdx].b0 <= b1 + 1) {
                if (merged[runIdx].b1 > b1) b1 = merged[runIdx].b1;
                ++runIdx;
            }

            poly.clear();
            poly.reserve((b1 - b0 + 3) * 2);

            /* Connect seamlessly to already-valid left neighbor bucket. */
            if (b0 > 0 && m_buckets[b0 - 1].valid) {
                const PlotBucket &lb = m_buckets[b0 - 1];
                if (lb.imin <= lb.imax) {
                    poly.append(toPx(lb.imax, lb.vmax));
                } else {
                    poly.append(toPx(lb.imin, lb.vmin));
                }
            }

            for (int bkt = b0; bkt <= b1; ++bkt) {
                const PlotBucket &pb = m_buckets[bkt];
                if (!pb.valid) continue;
                if (pb.imin <= pb.imax) {
                    poly.append(toPx(pb.imin, pb.vmin));
                    if (pb.imax != pb.imin) poly.append(toPx(pb.imax, pb.vmax));
                } else {
                    poly.append(toPx(pb.imax, pb.vmax));
                    poly.append(toPx(pb.imin, pb.vmin));
                }
            }

            /* Connect seamlessly to already-valid right neighbor bucket. */
            if (b1 + 1 < totalBuckets && m_buckets[b1 + 1].valid) {
                const PlotBucket &rb = m_buckets[b1 + 1];
                if (rb.imin <= rb.imax) {
                    poly.append(toPx(rb.imin, rb.vmin));
                } else {
                    poly.append(toPx(rb.imax, rb.vmax));
                }
            }

            if (poly.size() >= 2) {
                painter.drawPolyline(poly.constData(), poly.size());
                m_livePointsPlotted += (uint64_t)poly.size();
            } else if (poly.size() == 1) {
                painter.save();
                painter.setPen(Qt::NoPen);
                painter.setBrush(QColor(59, 130, 246));
                painter.drawEllipse(poly[0], 1.5, 1.5);
                painter.restore();
                m_livePointsPlotted += 1U;
            }
        }
    } else {
        for (uint32_t bi = 0; bi < nblocks; ++bi) {
            uint32_t begin = blocks[bi].begin;
            uint32_t count = blocks[bi].count;
            if (count == 0U || begin >= m_nfreq) continue;
            uint32_t end = std::min(m_nfreq, begin + count);

            bool hasLeft = (begin > 0U) && isIndexCompleted(begin - 1U);
            bool hasRight = (end < m_nfreq) && isIndexCompleted(end);
            insertInterval(begin, end);

            poly.clear();
            poly.reserve((int)(end - begin) + 2);
            if (hasLeft) poly.append(toPx(begin - 1U, data[begin - 1U]));
            for (uint32_t i = begin; i < end; ++i) poly.append(toPx(i, data[i]));
            if (hasRight) poly.append(toPx(end, data[end]));

            if (poly.size() >= 2) {
                painter.drawPolyline(poly.constData(), poly.size());
                m_livePointsPlotted += (uint64_t)poly.size();
            } else if (poly.size() == 1) {
                painter.save();
                painter.setPen(Qt::NoPen);
                painter.setBrush(QColor(59, 130, 246));
                painter.drawEllipse(poly[0], 1.5, 1.5);
                painter.restore();
                m_livePointsPlotted += 1U;
            }
        }
    }

    ++m_liveIncrementalDraws;
    update();
}

void SpectrumPlotWidget::ingestLiveBlocksNoPaint(const lc_block_range_t *blocks, uint32_t nblocks) {
    if (!m_streaming || !m_liveBuf || !blocks || nblocks == 0U || m_nfreq == 0U) return;
    const float *data = lc_nll_buf_data(m_liveBuf);
    if (!data) return;

    int plotW = width() - PAD_L - PAD_R;
    const bool dense = useDenseBuckets(plotW);
    if (dense && m_bucketPlotW != plotW) {
        rebuildBucketsFromSource(plotW);
    }
    const int totalBuckets = m_buckets.size();
    const double bucketSize = (dense && totalBuckets > 0) ? ((double)m_nfreq / (double)totalBuckets) : 1.0;

    for (uint32_t bi = 0; bi < nblocks; ++bi) {
        uint32_t begin = blocks[bi].begin;
        uint32_t count = blocks[bi].count;
        if (count == 0U || begin >= m_nfreq) continue;
        uint32_t end = std::min(m_nfreq, begin + count);
        insertInterval(begin, end);

        for (uint32_t i = begin; i < end; ++i) {
            float v = data[i];
            if (v > m_dataYMax) m_dataYMax = v;
        }

        if (dense && totalBuckets > 0) {
            int b0 = std::clamp((int)std::floor((double)begin / bucketSize), 0, totalBuckets - 1);
            while (b0 > 0 && bucketEndIdx(b0 - 1, bucketSize, m_nfreq) > begin) --b0;
            int b1 = std::clamp((int)std::floor((double)(end - 1U) / bucketSize), 0, totalBuckets - 1);
            while (b1 + 1 < totalBuckets && bucketStartIdx(b1 + 1, bucketSize) < end) ++b1;

            for (int bkt = b0; bkt <= b1; ++bkt) {
                uint32_t i0 = std::max(begin, bucketStartIdx(bkt, bucketSize));
                uint32_t i1 = std::min(end, bucketEndIdx(bkt, bucketSize, m_nfreq));
                if (i0 >= i1) continue;
                PlotBucket &pb = m_buckets[bkt];
                for (uint32_t i = i0; i < i1; ++i) {
                    float v = data[i];
                    if (!pb.valid) {
                        pb.valid = true;
                        pb.imin = i;
                        pb.imax = i;
                        pb.vmin = v;
                        pb.vmax = v;
                    } else {
                        if (v < pb.vmin) {
                            pb.vmin = v;
                            pb.imin = i;
                        }
                        if (v > pb.vmax) {
                            pb.vmax = v;
                            pb.imax = i;
                        }
                    }
                }
            }
        }
    }
}

void SpectrumPlotWidget::finishLiveStream(double fmin, double fstep, const QVector<float> &nll) {
    bool wasStreaming = m_streaming && (m_nfreq == (uint32_t)nll.size()) && (m_fmin == fmin);
    releaseLiveBuf();
    m_streaming = false;
    m_partialCompleted = false;
    m_fmin = fmin;
    m_fstep = fstep > 0.0 ? fstep : 1.0;
    m_nll = nll;
    m_nfreq = (uint32_t)nll.size();

    int plotW = width() - PAD_L - PAD_R;
    bool allIntervalsCovered = (m_completedIntervals.size() == 1U && m_completedIntervals.begin()->first == 0U &&
                                m_completedIntervals.begin()->second == m_nfreq);
    m_completedIntervals.clear();
    if (m_nfreq > 0U) m_completedIntervals.emplace(0U, m_nfreq);

    if (!wasStreaming || !allIntervalsCovered) {
        /* Fast runs that finished before the first timer tick: build buckets once. */
        float yMax = 0.0f;
        for (uint32_t i = 0; i < m_nfreq; ++i) {
            if (std::isfinite(m_nll[i]) && m_nll[i] > yMax) yMax = m_nll[i];
        }
        m_dataYMax = yMax;
        rebuildBucketsFromSource(plotW);
    }

    /* Tighten y-axis from live 15% headroom to exact 5% margin in O(plotW) from m_buckets. */
    m_axisYMax = (m_dataYMax > 0.0f ? m_dataYMax : 1.0f) * FINAL_Y_MARGIN;
    rebuildCanvasFromCache();
    update();
}

void SpectrumPlotWidget::stopLiveStreamKeepPartial(double fmin, double fstep, const QVector<float> &partialNll) {
    releaseLiveBuf();
    m_streaming = false;
    m_partialCompleted = true;
    m_fmin = fmin;
    m_fstep = fstep > 0.0 ? fstep : 1.0;
    m_nll = partialNll;
    m_nfreq = (uint32_t)partialNll.size();

    if (m_completedIntervals.empty() || m_nfreq == 0U) {
        clearData();
        return;
    }

    /* Tighten y-axis to exact 5% margin while preserving ONLY completed blocks (uncomputed stay blank). */
    m_axisYMax = (m_dataYMax > 0.0f ? m_dataYMax : 1.0f) * FINAL_Y_MARGIN;
    rebuildCanvasFromCache();
    update();
}

void SpectrumPlotWidget::cancelLiveStream() {
    releaseLiveBuf();
    m_streaming = false;
    m_partialCompleted = false;
    m_hasPress = false;
    m_dragging = false;
}

void SpectrumPlotWidget::setSelectedFrequency(double freq) {
    m_selectedFreq = freq;
    update();
}

double SpectrumPlotWidget::freqAtPixel(int px) const {
    int plotW = width() - PAD_L - PAD_R;
    if (plotW <= 0 || m_nfreq == 0U) return m_fmin;
    double xMin = freqAt(0U), xMax = freqAt(m_nfreq - 1U);
    double xSpan = xMax - xMin;
    if (xSpan < 1e-12) xSpan = 1.0;
    double frac = std::clamp((double)(px - PAD_L) / (double)plotW, 0.0, 1.0);
    return xMin + frac * xSpan;
}

void SpectrumPlotWidget::mousePressEvent(QMouseEvent *event) {
    if (m_streaming) {
        QFrame::mousePressEvent(event);
        return;
    }
    if (event->button() == Qt::MiddleButton && m_nfreq > 0U) {
        double freq = freqAtPixel(event->position().toPoint().x());
        emit middleClicked(freq);
        return;
    }
    if (event->button() == Qt::LeftButton && m_nfreq > 0U) {
        m_pressPos = event->position().toPoint();
        m_dragCurrent = m_pressPos;
        m_hasPress = true;
        m_dragging = false;
        return;
    }
    QFrame::mousePressEvent(event);
}

void SpectrumPlotWidget::mouseMoveEvent(QMouseEvent *event) {
    if (m_hasPress && !m_streaming) {
        if (!m_dragging && (event->position().toPoint() - m_pressPos).manhattanLength() > DRAG_THRESHOLD_PX) m_dragging = true;
        if (m_dragging) {
            m_dragCurrent = event->position().toPoint();
            update();
            return;
        }
    }
    QFrame::mouseMoveEvent(event);
}

void SpectrumPlotWidget::mouseReleaseEvent(QMouseEvent *event) {
    if (event->button() == Qt::LeftButton && m_hasPress) {
        bool wasDrag = m_dragging;
        QPoint releasePos = event->position().toPoint();
        m_hasPress = false;
        m_dragging = false;
        if (!m_streaming) {
            if (wasDrag) {
                int x0 = std::min(m_pressPos.x(), releasePos.x());
                int x1 = std::max(m_pressPos.x(), releasePos.x());
                double f0 = freqAtPixel(x0), f1 = freqAtPixel(x1);
                emit rangeSelected(f0, f1);
            } else {
                double freq = freqAtPixel(releasePos.x());
                m_selectedFreq = freq;
                emit frequencyClicked(freq);
            }
        }
        update();
        return;
    }
    QFrame::mouseReleaseEvent(event);
}

void SpectrumPlotWidget::resizeEvent(QResizeEvent *event) {
    QFrame::resizeEvent(event);
    int plotW = width() - PAD_L - PAD_R;
    if (m_nfreq > 0U && useDenseBuckets(plotW) && m_bucketPlotW != plotW) {
        rebuildBucketsFromSource(plotW);
    }
    m_canvasDirty = true;
}

void SpectrumPlotWidget::ensureCanvasSurface() {
    const qreal dpr = devicePixelRatioF();
    const QSize targetSize(std::max(1, (int)std::round(width() * dpr)), std::max(1, (int)std::round(height() * dpr)));
    if (m_canvas.isNull() || m_canvas.size() != targetSize || std::abs(m_canvas.devicePixelRatio() - dpr) > 1e-3) {
        m_canvas = QPixmap(targetSize);
        m_canvas.setDevicePixelRatio(dpr);
    }
}

void SpectrumPlotWidget::drawCanvasBackground(QPainter &painter, int w, int h, int plotW, int plotH, bool emptyState) const {
    painter.fillRect(QRect(0, 0, w, h), QColor(0x1a, 0x1a, 0x1f));

    // Title
    painter.setPen(QColor(203, 213, 225));
    painter.setFont(QFont("sans-serif", 9, QFont::Bold));
    painter.drawText(QRect(PAD_L, 4, plotW, 20), Qt::AlignCenter, m_title);

    if (emptyState) {
        painter.setPen(QPen(QColor(42, 42, 53), 1, Qt::DashLine));
        for (int i = 1; i < 6; i++) {
            int y = PAD_T + i * plotH / 6;
            painter.drawLine(PAD_L, y, PAD_L + plotW, y);
            int x = PAD_L + i * plotW / 6;
            painter.drawLine(x, PAD_T, x, PAD_T + plotH);
        }
        painter.setPen(QColor(100, 116, 139));
        painter.setFont(QFont("sans-serif", 11));
        painter.drawText(QRect(PAD_L, PAD_T, plotW, plotH), Qt::AlignCenter, "No data");
        return;
    }

    double xMin = freqAt(0U);
    double xMax = freqAt(m_nfreq - 1U);
    double xSpan = xMax - xMin;
    if (xSpan < 1e-12) xSpan = 1.0;

    float yMax = (std::isfinite(m_axisYMax) && m_axisYMax > 0.0f) ? m_axisYMax : 1.0f;
    float ySpan = yMax;

    // Grid
    painter.setPen(QPen(QColor(42, 42, 53), 1, Qt::DashLine));
    const int gridN = 6;
    for (int i = 0; i <= gridN; i++) {
        int gy = PAD_T + i * plotH / gridN;
        painter.drawLine(PAD_L, gy, PAD_L + plotW, gy);
        int gx = PAD_L + i * plotW / gridN;
        painter.drawLine(gx, PAD_T, gx, PAD_T + plotH);
    }

    // Axes
    painter.setPen(QPen(QColor(100, 116, 139), 1.2));
    painter.drawLine(PAD_L, PAD_T + plotH, PAD_L + plotW, PAD_T + plotH);
    painter.drawLine(PAD_L, PAD_T, PAD_L, PAD_T + plotH);

    // Tick labels
    painter.setPen(QColor(148, 163, 184));
    painter.setFont(QFont("sans-serif", 9));
    int yDecimals = (int)std::floor(-std::log10((double)ySpan / 100.0));
    if (yDecimals < 0) yDecimals = 0;
    if (yDecimals > 6) yDecimals = 6;
    for (int i = 0; i <= gridN; i++) {
        float val = yMax - (float)i * ySpan / gridN;
        int gy = PAD_T + i * plotH / gridN;
        painter.drawText(QRect(2, gy - 8, PAD_L - 6, 16), Qt::AlignRight | Qt::AlignVCenter, QString::number(val, 'f', yDecimals));
    }
    int xDecimals = (std::fabs(xMax) > 1000.0 || std::fabs(xMin) > 1000.0) ? 0 : 3;
    for (int i = 0; i <= gridN; i += 2) {
        double val = xMin + (double)i * xSpan / gridN;
        int gx = PAD_L + i * plotW / gridN;
        painter.drawText(QRect(gx - 30, PAD_T + plotH + 4, 60, 16), Qt::AlignCenter, QString::number(val, 'f', xDecimals));
    }
    painter.setPen(QColor(148, 163, 184));
    painter.setFont(QFont("sans-serif", 8, QFont::Bold));
    painter.drawText(QRect(PAD_L, h - 14, plotW, 14), Qt::AlignCenter, "Frequency [1/d]");
}

void SpectrumPlotWidget::rebuildBucketsFromSource(int plotW) {
    m_buckets.clear();
    m_bucketPlotW = 0;
    if (!useDenseBuckets(plotW)) return;
    const float *data = activeDataPtr();
    int totalBuckets = std::max(1, (POINTS_PER_PIXEL_BUDGET / 2) * plotW);
    m_buckets.resize(totalBuckets);
    m_bucketPlotW = plotW;
    if (!data || m_completedIntervals.empty()) return;

    double bucketSize = (double)m_nfreq / (double)totalBuckets;
    for (const auto &kv : m_completedIntervals) {
        uint32_t begin = kv.first;
        uint32_t end = std::min(kv.second, m_nfreq);
        if (begin >= end) continue;
        int b0 = std::clamp((int)std::floor((double)begin / bucketSize), 0, totalBuckets - 1);
        while (b0 > 0 && bucketEndIdx(b0 - 1, bucketSize, m_nfreq) > begin) --b0;
        int b1 = std::clamp((int)std::floor((double)(end - 1U) / bucketSize), 0, totalBuckets - 1);
        while (b1 + 1 < totalBuckets && bucketStartIdx(b1 + 1, bucketSize) < end) ++b1;

        for (int bkt = b0; bkt <= b1; ++bkt) {
            uint32_t i0 = std::max(begin, bucketStartIdx(bkt, bucketSize));
            uint32_t i1 = std::min(end, bucketEndIdx(bkt, bucketSize, m_nfreq));
            if (i0 >= i1) continue;
            PlotBucket &pb = m_buckets[bkt];
            for (uint32_t i = i0; i < i1; ++i) {
                float v = data[i];
                if (!pb.valid) {
                    pb.valid = true;
                    pb.imin = i;
                    pb.imax = i;
                    pb.vmin = v;
                    pb.vmax = v;
                } else {
                    if (v < pb.vmin) {
                        pb.vmin = v;
                        pb.imin = i;
                    }
                    if (v > pb.vmax) {
                        pb.vmax = v;
                        pb.imax = i;
                    }
                }
            }
        }
    }
}

void SpectrumPlotWidget::rebuildCanvasFromCache() {
    int w = width();
    int h = height();
    int plotW = w - PAD_L - PAD_R;
    int plotH = h - PAD_T - PAD_B;
    if (plotW <= 0 || plotH <= 0) {
        m_canvasDirty = true;
        return;
    }

    ensureCanvasSurface();
    QPainter painter(&m_canvas);
    painter.setRenderHint(QPainter::Antialiasing);

    if (m_nfreq == 0U) {
        drawCanvasBackground(painter, w, h, plotW, plotH, true);
        m_canvasDirty = false;
        return;
    }

    drawCanvasBackground(painter, w, h, plotW, plotH, false);

    const float *data = activeDataPtr();
    if (!data && m_buckets.isEmpty()) {
        m_canvasDirty = false;
        return;
    }

    double xMin = freqAt(0U);
    double xMax = freqAt(m_nfreq - 1U);
    double xSpan = xMax - xMin;
    if (xSpan < 1e-12) xSpan = 1.0;
    float ySpan = (std::isfinite(m_axisYMax) && m_axisYMax > 0.0f) ? m_axisYMax : 1.0f;

    auto toPxCoord = [&](double freq, float val) {
        double px = PAD_L + ((freq - xMin) / xSpan) * plotW;
        double py = PAD_T + plotH - ((double)val / (double)ySpan) * plotH;
        return QPointF(px, py);
    };

    painter.setClipRect(QRect(PAD_L, PAD_T, plotW, plotH));
    painter.setPen(QPen(QColor(59, 130, 246), 1.2));
    painter.setBrush(Qt::NoBrush);

    double pointsPerPixel = (double)m_nfreq / (double)plotW;

    if (useDenseBuckets(plotW)) {
        if (m_bucketPlotW != plotW) rebuildBucketsFromSource(plotW);
        QVector<QPointF> poly;
        poly.reserve(m_buckets.size() * 2);

        auto flushPoly = [&]() {
            if (poly.size() >= 2) {
                painter.drawPolyline(poly.constData(), poly.size());
                if (m_streaming) m_livePointsPlotted += (uint64_t)poly.size();
            } else if (poly.size() == 1) {
                painter.save();
                painter.setPen(Qt::NoPen);
                painter.setBrush(QColor(59, 130, 246));
                painter.drawEllipse(poly[0], 1.5, 1.5);
                painter.restore();
                if (m_streaming) m_livePointsPlotted += 1U;
            }
            poly.clear();
        };

        for (int bkt = 0; bkt < m_buckets.size(); ++bkt) {
            const PlotBucket &pb = m_buckets[bkt];
            if (!pb.valid) {
                flushPoly();
                continue;
            }
            if (pb.imin <= pb.imax) {
                poly.append(toPxCoord(freqAt(pb.imin), pb.vmin));
                if (pb.imax != pb.imin) poly.append(toPxCoord(freqAt(pb.imax), pb.vmax));
            } else {
                poly.append(toPxCoord(freqAt(pb.imax), pb.vmax));
                poly.append(toPxCoord(freqAt(pb.imin), pb.vmin));
            }
        }
        flushPoly();
    } else if (!m_streaming && !m_partialCompleted && pointsPerPixel < OVERZOOM_POINTS_PER_PIXEL && m_nfreq >= 2U && data) {
        /* Sparse completed spectrum: local not-a-knot cubic spline. */
        int cnt = (int)m_nfreq;
        QVector<QPointF> poly;
        if (cnt >= 3) {
            QVector<double> xs(cnt), ys(cnt);
            for (int k = 0; k < cnt; ++k) {
                xs[k] = freqAt((uint32_t)k);
                ys[k] = (double)data[k];
            }
            QVector<double> M = splineMoments(xs, ys);
            double a = std::max(xMin, xs[0]);
            double b = std::min(xMax, xs[cnt - 1]);
            int nSamples = std::max(64, (int)(plotW * SPLINE_SAMPLES_PER_PIXEL));
            poly.reserve(nSamples);
            int seg = 0;
            for (int s = 0; s < nSamples; ++s) {
                double xp = a + (b - a) * (double)s / (double)(nSamples - 1);
                double yp = splineEval(xs, ys, M, xp, seg);
                if (!std::isfinite(yp)) continue;
                if (yp < 0.0) yp = 0.0;
                poly.append(toPxCoord(xp, (float)yp));
            }
        } else {
            for (uint32_t i = 0; i < m_nfreq; ++i) poly.append(toPxCoord(freqAt(i), data[i]));
        }
        if (poly.size() >= 2) {
            painter.drawPolyline(poly.constData(), poly.size());
        } else if (poly.size() == 1) {
            painter.setPen(Qt::NoPen);
            painter.setBrush(QColor(59, 130, 246));
            painter.drawEllipse(poly[0], 1.5, 1.5);
        }
    } else if (data) {
        /* Moderate density or streaming/partial sparse: draw each completed interval cleanly. */
        QVector<QPointF> poly;
        for (const auto &kv : m_completedIntervals) {
            uint32_t begin = kv.first;
            uint32_t end = std::min(kv.second, m_nfreq);
            if (begin >= end) continue;
            poly.clear();
            poly.reserve((int)(end - begin));
            for (uint32_t i = begin; i < end; ++i) poly.append(toPxCoord(freqAt(i), data[i]));
            if (poly.size() >= 2) {
                painter.drawPolyline(poly.constData(), poly.size());
                if (m_streaming) m_livePointsPlotted += (uint64_t)poly.size();
            } else if (poly.size() == 1) {
                painter.save();
                painter.setPen(Qt::NoPen);
                painter.setBrush(QColor(59, 130, 246));
                painter.drawEllipse(poly[0], 1.5, 1.5);
                painter.restore();
                if (m_streaming) m_livePointsPlotted += 1U;
            }
        }
    }

    m_canvasDirty = false;
}

void SpectrumPlotWidget::paintEvent(QPaintEvent *event) {
    QFrame::paintEvent(event);

    int w = width();
    int h = height();
    int plotW = w - PAD_L - PAD_R;
    int plotH = h - PAD_T - PAD_B;
    if (plotW <= 0 || plotH <= 0) return;

    const qreal dpr = devicePixelRatioF();
    const QSize wantSize(std::max(1, (int)std::round(w * dpr)), std::max(1, (int)std::round(h * dpr)));
    if (m_canvasDirty || m_canvas.isNull() || m_canvas.size() != wantSize) {
        rebuildCanvasFromCache();
    }

    QPainter painter(this);
    painter.drawPixmap(0, 0, m_canvas);

    // Lightweight overlay 1: selected-frequency vertical line
    if (!m_streaming && m_selectedFreq >= 0.0 && m_nfreq > 0U) {
        double xMin = freqAt(0U);
        double xMax = freqAt(m_nfreq - 1U);
        double xSpan = xMax - xMin;
        if (m_selectedFreq >= xMin && m_selectedFreq <= xMax && xSpan > 1e-12) {
            int ix = PAD_L + (int)std::round(((m_selectedFreq - xMin) / xSpan) * plotW);
            painter.setPen(QPen(QColor(245, 158, 11), 1));
            painter.drawLine(ix, PAD_T, ix, PAD_T + plotH);
        }
    }

    // Lightweight overlay 2: rubber-band drag rectangle
    if (m_dragging) {
        int x0 = std::min(m_pressPos.x(), m_dragCurrent.x());
        int x1 = std::max(m_pressPos.x(), m_dragCurrent.x());
        QRect r(x0, PAD_T, x1 - x0, plotH);
        painter.setPen(QPen(QColor(59, 130, 246, 200), 1));
        painter.setBrush(QColor(59, 130, 246, 50));
        painter.drawRect(r);
    }

    // Lightweight overlay 3: progress percentage in upper-right corner
    if (!m_progressText.isEmpty()) {
        painter.setPen(QColor(203, 213, 225));
        painter.setFont(QFont("sans-serif", 12, QFont::Bold));
        painter.drawText(QRect(PAD_L, PAD_T, plotW - 6, 22), Qt::AlignRight | Qt::AlignVCenter, m_progressText);
    }
}
