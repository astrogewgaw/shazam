#ifndef SHAZAM_TEL_H
#define SHAZAM_TEL_H

#include <sys/shm.h>

#include <chrono>
#include <cstdint>
#include <string>
#include <vector>

#include "hdr.h"

namespace shazam {
#ifdef __cplusplus
  extern "C" {
#endif

  enum {
    MaxPols = 4,
    MaxSamples = (16 * 8),
    Channels = CHANNEL,
    WordSize = sizeof(short),
    WordMask = 0xffff,
    TotalWords = MaxPols * MaxSamples * Channels,
    RecSize = TotalWords * WordSize,
  };

  enum {
    UnInitialized = 1 << 0,
    Marked = 1 << 1,
    GoodData = 1 << 2,
    AcqOver = 1 << 3,
    GPSpresent = 1 << 8,
    BlockErr = 1 << 13,
    TimeErr = 1 << 14,
    SimData = 1 << 15
  };

  enum { MaxGPS = 16, MaxBLK = 64, MaxRecs = 8, ExtraWords = 32, ExtraBuf = ExtraWords * WordSize };

  enum {
    PC2IST,
    PCref,
    ISTref,
    TimeParams,
    PC2BLK = PC2IST,
    BLKref = ISTref,
    SeqParams = TimeParams
  };

  enum { SetCount = 100, SetTime, GetTime };

  typedef struct {
    unsigned short flag;
    unsigned short count;
    int seq;
    long tv[2];
  } TimeType;

  enum { TimeSz = sizeof(TimeType) };

  typedef struct {
    unsigned data_flag;
    unsigned dbuf_seq;
    unsigned time_err;
    unsigned blocks;
    double prev_time;
    TimeType block_time;
  } RackInfoType;

  typedef struct {
    unsigned rec_flag;
    unsigned rec_seq;
    unsigned beg_off;
    unsigned short* begp;
    double pc_time;
    double rec_time;
    struct timeval timestamp_gps;
    double blk_nano;
    int AcqSeqNo;
    struct timeval timestamp_pc;
  } RecType;

  typedef struct {
    unsigned acq_flag;
    unsigned mark_num;
    unsigned dummy;
    void* shmp;
    long ref_time;
    long tzoff;
    double blk_time;
    double pc2ist[TimeParams];
    double pc2blk[SeqParams];
    double gps_val[MaxGPS];
    double blk_val[MaxBLK];
    unsigned gps_seq[MaxGPS];
    unsigned blk_seq[MaxBLK];
    int gps_ind, blk_ind;
    RecType rec[MaxRecs + 1];
    int rec_ind;
    double RecStartTime[MaxRecs + 1];
    int marker_offsets[3][5];
  } GlobalInfoType;

  enum {
    ShmKey = 1034,
    PageSize = 4096,
    ShmDataOff = ((sizeof(GlobalInfoType) + ExtraBuf) / PageSize + 1) * PageSize,
    ShmDataSize = (((MaxRecs + 1) * RecSize + ExtraBuf) / PageSize + 1) * PageSize,
    ShmSize = ShmDataOff + ShmDataSize
  };

#define FFT_CYCLE CHANNEL * 2
#define BLK_INTEG 8192
#define BASE_CLK 400.0e6

#ifdef __cplusplus
  }
#endif

  constexpr int TELHDRKEY = 1050;
  constexpr int TELBUFKEY = ShmKey;
  constexpr int TELBLKSAMPS = 32 * 25;  // Samples per record (block): 800, i.e. 1.048576 s.

  /**
   * The multi-beam TEL ring buffer, written by the beamformer on each beam host.
   *
   * The buffer holds MaxRecs records. Record r starts at rec[r].beg_off bytes from the start of the
   * shared memory, and holds nbeamspernode beams one after the other, each blksamps() x nf()
   * samples of SIGNED 8-bit data, with time along the slow axis.
   */
  class TELRing {
  public:
    /** Attach to an existing ring buffer, read-only. **/
    explicit TELRing(int hdrkey = TELHDRKEY, int bufkey = TELBUFKEY);

    /** Create (or attach to) a ring buffer for writing, laid out from the given header. **/
    TELRing(const BeamHeaderType& hdr, int hdrkey = TELHDRKEY, int bufkey = TELBUFKEY);

    ~TELRing();
    TELRing(const TELRing&) = delete;
    TELRing& operator=(const TELRing&) = delete;
    TELRing(TELRing&& other) noexcept;
    TELRing& operator=(TELRing&& other) noexcept;

    /** Mark both segments for removal once every process has detached. **/
    static void destroy(int hdrkey = TELHDRKEY, int bufkey = TELBUFKEY);

    MODE mode() const { return m_mode; }
    bool opened() const { return m_opened; }

    /** Header. **/
    void update();  // Re-read the header (READ mode) after the beamformer changes it.
    const HeaderInfo& info() const { return m_info; }
    BeamHeaderType* hdrptr() const { return m_hdrptr; }
    GlobalInfoType* bufptr() const { return m_bufptr; }

    int nf() const { return m_info.nf; }
    double dt() const { return m_info.dt; }
    int nbits() const { return 8; }
    bool issigned() const { return true; }
    int nbeams() const { return m_info.nbeamspernode; }

    /** Layout. **/
    static constexpr int maxrecs() { return MaxRecs; }
    static constexpr int blksamps() { return TELBLKSAMPS; }
    long blksize() const { return (long)blksamps() * nf(); }  // One beam, one record.
    long recsize() const { return blksize() * nbeams(); }    // All beams, one record.
    long shmsize() const;
    long dataoffset() const;  // Offset of the first record, as laid out in WRITE mode.
    double blktime() const { return blksamps() * dt(); }

    /** Acquisition state. **/
    unsigned acqflag() const { return m_bufptr->acq_flag; }
    bool acqover() const { return acqflag() & AcqOver; }
    bool gpsok() const { return acqflag() & GPSpresent; }
    bool acqok() const { return !(acqflag() & UnInitialized); }
    int recind() const { return m_bufptr->rec_ind; }
    int blkind() const { return m_bufptr->blk_ind; }
    unsigned blkseq(int i) const { return m_bufptr->blk_seq[i % MaxBLK]; }
    unsigned lastseq() const;  // Sequence number of the latest block acquired.
    long reftime() const { return m_bufptr->ref_time; }

    /** Records. **/
    const RecType& rec(int r) const { return m_bufptr->rec[wrap(r)]; }
    RecType& rec(int r) { return m_bufptr->rec[wrap(r)]; }
    int currec() const;           // Index of the latest record written.
    unsigned curblk() const;      // Sequence number of the latest record written.
    int findrec(unsigned seq) const;  // Index of the record holding block seq, or -1.
    bool marked(int r) const { return rec(r).rec_flag & Marked; }
    bool dataok(int r) const { return rec(r).rec_flag & GoodData; }
    double unixtime(int r) const { return shazam::unixtime(rec(r).timestamp_gps, rec(r).blk_nano); }
    std::vector<std::chrono::system_clock::time_point> timestamps() const;

    /** Zero-copy data access. **/
    View<int8_t> view(int r) const;            // All beams of record r.
    View<int8_t> view(int r, int beam) const;  // One beam of record r.

    /** Copying data in and out. **/
    void getrec(int r, int beam, int8_t* out) const;
    std::vector<int8_t> getrec(int r, int beam) const;
    void putrec(int r, int beam, const int8_t* in);
    std::vector<int8_t> getblk(int beam, unsigned seq) const;
    std::vector<int8_t> getblks(int beam, unsigned seq0, unsigned seqN) const;
    std::vector<int8_t> getslice(int beam, double tbeg, double tend) const;

  private:
    MODE m_mode = READ;
    bool m_opened = false;
    int m_hdrkey = TELHDRKEY;
    int m_bufkey = TELBUFKEY;
    int m_hdrid = -1;
    int m_bufid = -1;
    BeamHeaderType* m_hdrptr = nullptr;
    GlobalInfoType* m_bufptr = nullptr;
    size_t m_bufsize = 0;
    HeaderInfo m_info;

    static int wrap(int r) { return ((r % MaxRecs) + MaxRecs) % MaxRecs; }
    void attachbuf(int flags);
    void detach() noexcept;
    void checkbeam(int beam) const;
  };
}  // namespace shazam

#endif
