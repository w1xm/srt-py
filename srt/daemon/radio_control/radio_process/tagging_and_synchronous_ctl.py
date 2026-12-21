"""
Metadata tagging and synchronous calibrator control for the X300.
Updated version, 2026-12-20 #dsheen (rewritten with Claude code)

All bookkeeping is done in samples counted from the start of the stream.
Integration boundaries are the samples at multiples of interval_samples.

When the requested calibrator state (cal_state) changes, a timed GPIO command
is sent to land on the first integration boundary the radio has not yet
reached, and that boundary is remembered. When that boundary sample comes back
from the radio it is tagged with the new state. So every boundary tag
describes the integration that STARTS at that sample.

Radio (USRP) time is used only where it has to be:
  * the timed GPIO command, which UHD takes as a time_spec in seconds
  * the rx_time value on each boundary tag, so files get radio-clock times
Both come from UHD's own rx_time tag:
    time(sample n) = anchor_time + (n - anchor_offset) / anchor_rate
UHD re-sends rx_time (with rx_rate) at stream start, after retunes, rate
changes and overflows. Each one re-anchors the mapping; if a new tag disagrees
with the old mapping at the same rate, samples were dropped (overflow) and a
warning is logged.

Each boundary sample carries these tags on every channel:
  metadata      : the radio metadata dict, plus cal_on = calibrator state
                  in effect for the integration starting here
  rx_time       : (uint64 secs, double frac) radio time of this sample
  rx_freq       : center frequency
  sample_index  : uint64 sample count from start of stream (== tag offset)

UHD's own rx_time / rx_freq tags are NOT passed downstream (they land at
arbitrary offsets, e.g. retunes, and would collide with the boundary tags once
integrated). All other incoming tags are forwarded unchanged.

Assumptions / caveats:
  * The host lags the radio by less than margin_s (default 0.25 s), so a
    command scheduled past n_end + margin really is in the radio's future.
  * The device command time is global. Anything else that calls
    set_command_time / clear_command_time concurrently (e.g. set_rf_freq in the
    top block, from the XMLRPC thread) can interfere with the timed GPIO
    write. Serialise those if retunes happen while the calibrator is toggling.
  * Changing the integration length (cal_interval / samp_rate /
    interval_samples) clears pending changes; the integration spanning the
    change may be mislabelled.
"""
import numpy as np
import pmt
from gnuradio import gr

KEY_RX_TIME = pmt.intern("rx_time")
KEY_RX_RATE = pmt.intern("rx_rate")
KEY_RX_FREQ = pmt.intern("rx_freq")
KEY_METADATA = pmt.intern("metadata")
KEY_CAL_ON = pmt.intern("cal_on")
KEY_SAMPLE_INDEX = pmt.intern("sample_index")


class tagging_and_ctl(gr.sync_block):
    def __init__(
        self,
        num_channels=2,
        cal_mask=0xFFF,
        cal_state=0,
        cal_interval=1.0,
        samp_rate=32e3,
        center_frequency=1.42e9,
        metadata_pmt=pmt.to_pmt({"num_bins": 512}),
        margin_s=0.25,
    ):
        gr.sync_block.__init__(
            self,
            name="metadata_tagging_and_control",
            in_sig=[np.complex64] * num_channels,
            out_sig=[np.complex64] * num_channels,
        )
        # Tags are propagated by hand (see work) so UHD's rx_time/rx_freq
        # don't travel downstream alongside the boundary tags.
        self.set_tag_propagation_policy(gr.TPP_DONT)
        self.log = gr.logger("tagging_and_ctl")

        # Scheduling state. Hardware GPIO is driven to 0 by the top block at
        # startup, so both start at 0; a nonzero initial cal_state is
        # scheduled on the first boundary like any other change.
        self.pending = {}  # boundary index m -> state taking effect at m*I
        self.applied_state = 0  # state of the integration currently running
        self.scheduled_state = 0  # last state sent to the radio
        self.anchor = None  # (secs, frac, sample_offset, rate)

        self.num_channels = num_channels
        self.cal_mask = cal_mask
        self.cal_state = cal_state
        self.center_frequency = center_frequency
        self.metadata_pmt = metadata_pmt
        self.margin_s = margin_s

        self._samp_rate = float(samp_rate)
        self._cal_interval = float(cal_interval)
        self._interval_samples = None
        self._update_interval()

        self.message_port_register_out(pmt.intern("command"))
        self.message_port_register_out(pmt.intern("time_reference"))

    # ------------------------------------------------------------------
    # Integration length. The top block sets cal_interval and samp_rate;
    # the boundary grid is always an integer number of samples.
    # ------------------------------------------------------------------
    @property
    def cal_interval(self):
        return self._cal_interval

    @cal_interval.setter
    def cal_interval(self, value):
        self._cal_interval = float(value)
        self._update_interval()

    @property
    def samp_rate(self):
        return self._samp_rate

    @samp_rate.setter
    def samp_rate(self, value):
        self._samp_rate = float(value)
        self._update_interval()

    @property
    def interval_samples(self):
        return self._interval_samples

    @interval_samples.setter
    def interval_samples(self, value):
        self._set_interval_samples(int(value))

    def _update_interval(self):
        self._set_interval_samples(int(round(self._samp_rate * self._cal_interval)))

    def _set_interval_samples(self, new):
        if new <= 0 or new == self._interval_samples:
            return
        if self._interval_samples is not None and self.pending:
            self.log.warn(
                "integration length changed with calibrator change pending; "
                "the integration spanning the change may be mislabelled"
            )
        self._interval_samples = new
        self.pending.clear()
        self.applied_state = self.scheduled_state

    # ------------------------------------------------------------------
    # Sample <-> radio time
    # ------------------------------------------------------------------
    def _sample_time(self, n):
        """Radio time of absolute sample n as (int secs, float frac)."""
        secs, frac, offset, rate = self.anchor
        t = frac + (n - offset) / rate
        whole = np.floor(t)
        return secs + int(whole), float(t - whole)

    def _update_anchor(self, nin):
        rates = {
            t.offset: pmt.to_double(t.value)
            for t in self.get_tags_in_window(0, 0, nin, KEY_RX_RATE)
        }
        time_tags = sorted(
            self.get_tags_in_window(0, 0, nin, KEY_RX_TIME), key=lambda t: t.offset
        )
        for tag in time_tags:
            secs, frac = pmt.to_python(tag.value)
            secs, frac = int(secs), float(frac)
            if self.anchor is not None:
                rate = rates.get(tag.offset, self.anchor[3])
                if rate == self.anchor[3]:
                    ps, pf = self._sample_time(tag.offset)
                    err = (secs - ps) + (frac - pf)
                    if abs(err) * rate > 2.0:
                        self.log.warn(
                            "rx_time discontinuity of {:.6f} s at sample {} "
                            "(overflow / dropped samples?)".format(err, tag.offset)
                        )
            else:
                rate = rates.get(tag.offset, self._samp_rate)
            self.anchor = (secs, frac, tag.offset, float(rate))

            # Radio time of sample 0 under this anchor
            start = secs + frac - tag.offset / float(rate)
            self.message_port_pub(
                pmt.intern("time_reference"),
                pmt.cons(pmt.intern("radio_start_time"), pmt.from_double(start)),
            )

    # ------------------------------------------------------------------
    # Tags and commands
    # ------------------------------------------------------------------
    def _forward_tags(self, nin):
        for ch in range(self.num_channels):
            for tag in self.get_tags_in_window(ch, 0, nin):
                if pmt.eq(tag.key, KEY_RX_TIME) or pmt.eq(tag.key, KEY_RX_FREQ):
                    continue
                self.add_item_tag(ch, tag.offset, tag.key, tag.value)

    def _tag_boundary(self, b):
        secs, frac = self._sample_time(b)
        meta = pmt.dict_add(
            self.metadata_pmt, KEY_CAL_ON, pmt.from_long(int(self.applied_state))
        )
        rx_time = pmt.make_tuple(pmt.from_uint64(secs), pmt.from_double(frac))
        rx_freq = pmt.from_double(float(self.center_frequency))
        index = pmt.from_uint64(b)
        for ch in range(self.num_channels):
            self.add_item_tag(ch, b, KEY_METADATA, meta)
            self.add_item_tag(ch, b, KEY_RX_TIME, rx_time)
            self.add_item_tag(ch, b, KEY_RX_FREQ, rx_freq)
            self.add_item_tag(ch, b, KEY_SAMPLE_INDEX, index)

    def _send_gpio_command(self, sample, state):
        secs, frac = self._sample_time(sample)

        gpio = pmt.make_dict()
        gpio = pmt.dict_add(gpio, pmt.intern("bank"), pmt.intern("FP0A"))
        gpio = pmt.dict_add(gpio, pmt.intern("attr"), pmt.intern("OUT"))
        gpio = pmt.dict_add(gpio, pmt.intern("value"), pmt.from_double(state))
        gpio = pmt.dict_add(gpio, pmt.intern("mask"), pmt.from_double(self.cal_mask))

        # Timed GPIO write: command time and GPIO in one message...
        cmd = pmt.make_dict()
        cmd = pmt.dict_add(
            cmd,
            pmt.intern("time"),
            pmt.cons(pmt.from_uint64(secs), pmt.from_double(frac)),
        )
        cmd = pmt.dict_add(cmd, pmt.intern("gpio"), gpio)
        self.message_port_pub(pmt.intern("command"), cmd)

        # ...then clear the command time so later commands aren't timed.
        clear = pmt.dict_add(pmt.make_dict(), pmt.intern("time"), pmt.PMT_NIL)
        self.message_port_pub(pmt.intern("command"), clear)

    # ------------------------------------------------------------------
    def work(self, input_items, output_items):
        nin = len(input_items[0])
        n0 = self.nitems_read(0)
        n_end = n0 + nin

        for ch in range(self.num_channels):
            output_items[ch][:] = input_items[ch]

        self._forward_tags(nin)
        self._update_anchor(nin)
        if self.anchor is None:
            return nin  # no radio time yet; nothing can be timed or tagged

        interval = self._interval_samples

        # 1) Tag every boundary in this buffer with the state in effect from it.
        first = -(-n0 // interval) * interval  # first multiple of interval >= n0
        for b in range(first, n_end, interval):
            m = b // interval
            for stale in [k for k in self.pending if k < m]:
                # Shouldn't happen; means a scheduled boundary was skipped.
                self.log.warn("pending calibrator change for boundary {} was "
                              "skipped".format(stale))
                self.applied_state = self.pending.pop(stale)
            self.applied_state = self.pending.pop(m, self.applied_state)
            self._tag_boundary(b)

        # 2) If a new state is requested, schedule it for the first boundary
        #    the radio hasn't reached yet (with margin for host lag/latency).
        requested = self.cal_state  # snapshot; set from another thread
        if requested != self.scheduled_state:
            margin = int(np.ceil(self.margin_s * self.anchor[3]))
            m = -(-(n_end + margin) // interval)
            self._send_gpio_command(m * interval, requested)
            self.pending[m] = requested
            self.scheduled_state = requested

        return nin