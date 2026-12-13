#ifndef SHAZAM_FRB_H
#define SHAZAM_FRB_H

#include <sys/shm.h>
#include <sys/time.h>

#include <chrono>
#include <cstdint>
#include <string>
#include <vector>

#include "hdr.h"

namespace shazam {
  constexpr int FRBMAXBLKS = 12;
  constexpr int FRBHDRKEY = 2031;
  constexpr int FRBBUFKEY = 2032;
  constexpr int FRBFFTSAMPS = 800;  // Samples per sub-block, i.e. per TEL record.
  constexpr int FRBSUBBLKS = 32;    // Sub-blocks (TEL records) per block.
  constexpr long FRBBLKSAMPS = (long)FRBFFTSAMPS * FRBSUBBLKS;

  /** The control structure at the start of the FRB buffer. The data follow it directly. **/
  typedef struct {
    unsigned int active;
    unsigned int status;
    unsigned int empty;
    double pctime;
    double reftime;
    double rectime;
    struct timeval timestamps[FRBMAXBLKS];
    double nanoseconds[FRBMAXBLKS];
    unsigned int flag;
    unsigned int curblk;
    unsigned int currec;
    unsigned int blksize;
    unsigned int nbeams;
    int overflow;
  } BeamBufferType;

  /** Ares declares the data as a flexible member right after `overflow`: no tail padding allowed. **/
  static_assert(sizeof(BeamBufferType) == 352, "BeamBufferType must match Ares's DataBuffer.");

  /**
   * The multi-beam FRB ring buffer, written by arachne (or Ares) and read by the search pipeline.
   *
   * It holds maxblks() blocks. Slot s holds nbeams() beams one after the other, each blksamps() x
   * nf() samples of UNSIGNED 8-bit data, time along the slow axis. Each block is built from
   * subblks() TEL records of subsamps() samples. Block number `seq` lives in slot seq % maxblks().
   * The block curblk() is being written; blocks curblk() - maxblks() + 1 ... curblk() - 1 are full.
   */
  class FRBRing {
  public:
    /** Attach to an existing ring buffer, read-only. **/
    explicit FRBRing(int hdrkey = FRBHDRKEY, int bufkey = FRBBUFKEY);

    /** Create (or attach to) a ring buffer for writing, laid out from the given header. **/
    FRBRing(const BeamHeaderType& hdr, int hdrkey = FRBHDRKEY, int bufkey = FRBBUFKEY);

    ~FRBRing();
    FRBRing(const FRBRing&) = delete;
    FRBRing& operator=(const FRBRing&) = delete;
    FRBRing(FRBRing&& other) noexcept;
    FRBRing& operator=(FRBRing&& other) noexcept;

    /** Mark both segments for removal once every process has detached. **/
    static void destroy(int hdrkey = FRBHDRKEY, int bufkey = FRBBUFKEY);

    MODE mode() const { return m_mode; }
    bool opened() const { return m_opened; }

    /** Header. **/
    void update();
    const HeaderInfo& info() const { return m_info; }
    BeamHeaderType* hdrptr() const { return m_hdrptr; }
    BeamBufferType* bufptr() const { return m_bufptr; }

    int nf() const { return m_info.nf; }
    double dt() const { return m_info.dt; }
    int nbits() const { return 8; }
    bool issigned() const { return false; }
    int nbeams() const { return m_info.nbeamspernode; }

    /** Layout. **/
    static constexpr int maxblks() { return FRBMAXBLKS; }
    static constexpr int subblks() { return FRBSUBBLKS; }
    static constexpr int subsamps() { return FRBFFTSAMPS; }
    static constexpr long blksamps() { return FRBBLKSAMPS; }
    long subsize() const { return (long)subsamps() * nf(); }  // One beam, one sub-block.
    long blksize() const { return blksamps() * nf(); }        // One beam, one block.
    long size() const { return maxblks() * nbeams() * blksize(); }
    long shmsize() const { return (long)sizeof(BeamBufferType) + size(); }
    double blktime() const { return blksamps() * dt(); }
    double timeofblk(unsigned seq) const { return seq * blktime(); }

    /** State. **/
    bool empty() const { return m_bufptr->empty; }
    bool status() const { return m_bufptr->status; }
    bool active() const { return m_bufptr->active; }
    unsigned flag() const { return m_bufptr->flag; }
    unsigned curblk() const { return m_bufptr->curblk; }
    unsigned currec() const { return m_bufptr->currec; }
    bool available(unsigned seq) const;  // True if block seq is complete and not yet overwritten.
    double unixtime(int slot) const;
    std::vector<std::chrono::system_clock::time_point> timestamps() const;

    /** Zero-copy data access. **/
    View<uint8_t> view(int slot, int beam) const;
    View<uint8_t> view(int slot, int beam, int sub) const;

    /** Copying data in and out. **/
    void putblk(int slot, int beam, const uint8_t* in);
    void putsub(int slot, int beam, int sub, const uint8_t* in);
    std::vector<uint8_t> getblk(int beam, unsigned seq) const;
    std::vector<uint8_t> getblks(int beam, unsigned seq0, unsigned seqN) const;
    std::vector<uint8_t> getslice(int beam, double tbeg, double tend) const;
    std::vector<uint8_t> getburst(int beam, double t0, double dm, double width) const;

  private:
    MODE m_mode = READ;
    bool m_opened = false;
    int m_hdrkey = FRBHDRKEY;
    int m_bufkey = FRBBUFKEY;
    int m_hdrid = -1;
    int m_bufid = -1;
    BeamHeaderType* m_hdrptr = nullptr;
    BeamBufferType* m_bufptr = nullptr;
    uint8_t* m_dataptr = nullptr;
    HeaderInfo m_info;

    static int wrap(int slot) { return ((slot % FRBMAXBLKS) + FRBMAXBLKS) % FRBMAXBLKS; }
    void attachbuf(int flags);
    void detach() noexcept;
    void checkbeam(int beam) const;
  };
}  // namespace shazam

#endif
