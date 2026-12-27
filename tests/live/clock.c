// Linux test device only. The Python harness runs it in a private temporary directory.
#include <alsa/pcm_external.h>
#include <stdint.h>
#include <sys/timerfd.h>
#include <unistd.h>

#ifdef INTEGER_DEVICE
typedef int16_t sample;
#define FORMAT SND_PCM_FORMAT_S16_LE
#define RATE 44100
#else
typedef float sample;
#define FORMAT SND_PCM_FORMAT_FLOAT_LE
#define RATE 48000
#endif

typedef struct {
    snd_pcm_ioplug_t io;
    unsigned pos;
    uint64_t pending;
    FILE *file;
} Clock;

static int idle(snd_pcm_ioplug_t *io) { return 0; }

static int prepare(snd_pcm_ioplug_t *io) {
    Clock *s = (Clock *)io;
    s->pos = 0;
    s->pending = 0;
    struct itimerspec t = {0};
    t.it_interval.tv_nsec = t.it_value.tv_nsec = 1000000000UL * io->period_size / io->rate;
    return timerfd_settime(io->poll_fd, 0, &t, NULL);
}

static int events(snd_pcm_ioplug_t *io, struct pollfd *p, unsigned n, unsigned short *result) {
    Clock *s = (Clock *)io;
    uint64_t ticks;
    *result = 0;
    if (read(io->poll_fd, &ticks, sizeof(ticks)) == sizeof(ticks)) {
        // Catch up after scheduler jitter, without wrapping past the application pointer.
        if (io->state == SND_PCM_STATE_RUNNING) {
            s->pending += ticks;
            uint64_t advance = s->pending > 3 ? 3 : s->pending;
            s->pos = (s->pos + advance * io->period_size) % io->buffer_size;
            s->pending -= advance;
        }
        *result = io->stream == SND_PCM_STREAM_CAPTURE ? POLLIN : POLLOUT;
    }
    return 0;
}

static snd_pcm_sframes_t pointer(snd_pcm_ioplug_t *io) { return ((Clock *)io)->pos; }

static snd_pcm_sframes_t transfer(snd_pcm_ioplug_t *io, const snd_pcm_channel_area_t *areas,
                                 snd_pcm_uframes_t offset, snd_pcm_uframes_t count) {
    Clock *s = (Clock *)io;
    sample *data = (sample *)areas->addr + offset;
    if (io->stream == SND_PCM_STREAM_CAPTURE) {
        if (fread(data, sizeof(sample), count, s->file) != count) return -EIO;
    } else if (fwrite(data, sizeof(sample), count, s->file) != count) {
        return -EIO;
    }
    return count;
}

static int finish(snd_pcm_ioplug_t *io) {
    Clock *s = (Clock *)io;
    if (s->file) fclose(s->file);
    close(io->poll_fd);
    free(s);
    return 0;
}

static const snd_pcm_ioplug_callback_t ops = {
    .start = idle, .stop = idle, .prepare = prepare, .pointer = pointer,
    .transfer = transfer, .close = finish, .poll_revents = events
};

SND_PCM_PLUGIN_DEFINE_FUNC(cdatclock) {
    Clock *s = calloc(1, sizeof(*s));
    if (!s) return -ENOMEM;
    snd_pcm_ioplug_t *io = &s->io;
    io->version = SND_PCM_IOPLUG_VERSION;
    io->name = "CDAT test clock";
    io->callback = &ops;
    io->poll_fd = timerfd_create(CLOCK_MONOTONIC, TFD_NONBLOCK);
    io->poll_events = POLLIN;
    s->file = stream == SND_PCM_STREAM_PLAYBACK ? fopen("output.raw", "wb") : fopen("input.raw", "rb");
    if (!s->file || io->poll_fd < 0) {
        finish(io);
        return -EIO;
    }
    int err = snd_pcm_ioplug_create(io, name, stream, mode);
    if (err < 0) {
        finish(io);
        return err;
    }
    unsigned access = SND_PCM_ACCESS_RW_INTERLEAVED, format = FORMAT;
    snd_pcm_ioplug_set_param_list(io, SND_PCM_IOPLUG_HW_ACCESS, 1, &access);
    snd_pcm_ioplug_set_param_list(io, SND_PCM_IOPLUG_HW_FORMAT, 1, &format);
    snd_pcm_ioplug_set_param_minmax(io, SND_PCM_IOPLUG_HW_CHANNELS, 1, 1);
    snd_pcm_ioplug_set_param_minmax(io, SND_PCM_IOPLUG_HW_RATE, RATE, RATE);
    unsigned bytes = 30 * sizeof(sample);
    snd_pcm_ioplug_set_param_minmax(io, SND_PCM_IOPLUG_HW_PERIOD_BYTES, bytes, bytes);
    snd_pcm_ioplug_set_param_minmax(io, SND_PCM_IOPLUG_HW_BUFFER_BYTES, bytes * 4, bytes * 4);
    snd_pcm_ioplug_set_param_minmax(io, SND_PCM_IOPLUG_HW_PERIODS, 4, 4);
    *pcmp = io->pcm;
    return 0;
}
SND_PCM_PLUGIN_SYMBOL(cdatclock)
