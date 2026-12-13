#include "shazam/tel.h"

#include <sys/ipc.h>
#include <sys/shm.h>

#include <cmath>
#include <cstring>
#include <stdexcept>
#include <utility>

namespace shazam {
  namespace {
    constexpr long TELEXTRABUF = 64;

    long pagealign(long n) { return (n / PageSize + 1) * PageSize; }

    size_t segsize(int id) {
      struct shmid_ds ds;
      if (shmctl(id, IPC_STAT, &ds) < 0) throw std::runtime_error("UNABLE TO STAT TEL SHM. ABORT.");
      return ds.shm_segsz;
    }
  }  // namespace

  TELRing::TELRing(int hdrkey, int bufkey) : m_mode(READ), m_hdrkey(hdrkey), m_bufkey(bufkey) {
    m_hdrid = shmget(m_hdrkey, 0, 0);
    if (m_hdrid < 0) throw std::runtime_error("UNABLE TO GET TEL HDR SHM ID. ABORT.");
    m_hdrptr = (BeamHeaderType*)shmat(m_hdrid, nullptr, SHM_RDONLY);
    if ((void*)m_hdrptr == (void*)-1) {
      m_hdrptr = nullptr;
      throw std::runtime_error("FAILED TO ATTACH TO TEL HDR SHM. ABORT.");
    }
    try {
      m_info = parsehdr(m_hdrptr);
      attachbuf(SHM_RDONLY);
    } catch (...) {
      detach();
      throw;
    }
    m_opened = true;
  }

  TELRing::TELRing(const BeamHeaderType& hdr, int hdrkey, int bufkey)
      : m_mode(WRITE), m_hdrkey(hdrkey), m_bufkey(bufkey) {
    m_hdrid = shmget(m_hdrkey, sizeof(BeamHeaderType), IPC_CREAT | 0666);
    if (m_hdrid < 0) throw std::runtime_error("UNABLE TO CREATE TEL HDR SHM. ABORT.");
    m_hdrptr = (BeamHeaderType*)shmat(m_hdrid, nullptr, 0);
    if ((void*)m_hdrptr == (void*)-1) {
      m_hdrptr = nullptr;
      throw std::runtime_error("FAILED TO ATTACH TO TEL HDR SHM. ABORT.");
    }
    try {
      std::memcpy(m_hdrptr, &hdr, sizeof(BeamHeaderType));
      m_info = parsehdr(m_hdrptr);
      attachbuf(0);
      std::memset(m_bufptr, 0, sizeof(GlobalInfoType));
      for (int r = 0; r <= MaxRecs; ++r) {
        m_bufptr->rec[r].beg_off = (unsigned)(dataoffset() + r * recsize());
        m_bufptr->rec[r].rec_flag = UnInitialized;
      }
      m_bufptr->acq_flag = UnInitialized;
    } catch (...) {
      detach();
      throw;
    }
    m_opened = true;
  }

  TELRing::~TELRing() { detach(); }

  TELRing::TELRing(TELRing&& other) noexcept { *this = std::move(other); }

  TELRing& TELRing::operator=(TELRing&& other) noexcept {
    if (this != &other) {
      detach();
      m_mode = other.m_mode;
      m_opened = std::exchange(other.m_opened, false);
      m_hdrkey = other.m_hdrkey;
      m_bufkey = other.m_bufkey;
      m_hdrid = std::exchange(other.m_hdrid, -1);
      m_bufid = std::exchange(other.m_bufid, -1);
      m_hdrptr = std::exchange(other.m_hdrptr, nullptr);
      m_bufptr = std::exchange(other.m_bufptr, nullptr);
      m_bufsize = std::exchange(other.m_bufsize, 0);
      m_info = std::move(other.m_info);
    }
    return *this;
  }

  void TELRing::destroy(int hdrkey, int bufkey) {
    for (int key : {hdrkey, bufkey}) {
      int id = shmget(key, 0, 0);
      if (id >= 0) shmctl(id, IPC_RMID, nullptr);
    }
  }

  void TELRing::attachbuf(int flags) {
    if (nf() <= 0) throw std::runtime_error("TEL HEADER HAS NO CHANNELS. ABORT.");
    if (nbeams() <= 0) throw std::runtime_error("TEL HEADER HAS NO BEAMS. ABORT.");
    if (flags & SHM_RDONLY) {
      m_bufid = shmget(m_bufkey, 0, 0);
      if (m_bufid < 0) throw std::runtime_error("UNABLE TO GET TEL BUF SHM ID. ABORT.");
    } else {
      m_bufid = shmget(m_bufkey, shmsize(), IPC_CREAT | 0666);
      if (m_bufid < 0) throw std::runtime_error("UNABLE TO CREATE TEL BUF SHM. ABORT.");
    }
    m_bufsize = segsize(m_bufid);
    m_bufptr = (GlobalInfoType*)shmat(m_bufid, nullptr, flags & SHM_RDONLY);
    if ((void*)m_bufptr == (void*)-1) {
      m_bufptr = nullptr;
      throw std::runtime_error("FAILED TO ATTACH TO TEL BUF SHM. ABORT.");
    }
  }

  void TELRing::detach() noexcept {
    if (m_bufptr != nullptr) shmdt(m_bufptr);
    if (m_hdrptr != nullptr) shmdt(m_hdrptr);
    m_bufptr = nullptr;
    m_hdrptr = nullptr;
    m_opened = false;
  }

  void TELRing::update() {
    if (!m_opened) throw std::runtime_error("TEL SHM NOT OPEN. ABORT.");
    HeaderInfo info = parsehdr(m_hdrptr);
    if (info.nf != m_info.nf || info.nbeamspernode != m_info.nbeamspernode)
      throw std::runtime_error("TEL HEADER CHANGED THE BUFFER LAYOUT. REOPEN. ABORT.");
    m_info = std::move(info);
  }

  long TELRing::dataoffset() const {
    return pagealign((long)sizeof(GlobalInfoType) + TELEXTRABUF);
  }

  long TELRing::shmsize() const {
    return dataoffset() + pagealign((long)(MaxRecs + 1) * recsize() + TELEXTRABUF);
  }

  unsigned TELRing::lastseq() const {
    int ind = blkind() > 0 ? blkind() - 1 : MaxBLK - 1;
    return blkseq(ind);
  }

  int TELRing::currec() const { return wrap(recind() - 1); }

  unsigned TELRing::curblk() const { return rec(currec()).rec_seq; }

  int TELRing::findrec(unsigned seq) const {
    for (int r = 0; r < MaxRecs; ++r)
      if (m_bufptr->rec[r].rec_seq == seq && !(m_bufptr->rec[r].rec_flag & UnInitialized)) return r;
    return -1;
  }

  std::vector<std::chrono::system_clock::time_point> TELRing::timestamps() const {
    std::vector<std::chrono::system_clock::time_point> stamps;
    for (int r = 0; r < MaxRecs; ++r) {
      const RecType& x = m_bufptr->rec[r];
      stamps.push_back(std::chrono::system_clock::time_point{
          std::chrono::duration_cast<std::chrono::system_clock::duration>(
              std::chrono::seconds{x.timestamp_gps.tv_sec}
              + std::chrono::microseconds{x.timestamp_gps.tv_usec}
              + std::chrono::nanoseconds{(long)x.blk_nano})});
    }
    return stamps;
  }

  void TELRing::checkbeam(int beam) const {
    if (!m_opened) throw std::runtime_error("TEL SHM NOT OPEN. ABORT.");
    if (beam < 0 || beam >= nbeams()) throw std::runtime_error("BEAM OUT OF RANGE. ABORT.");
  }

  View<int8_t> TELRing::view(int r) const {
    if (!m_opened) throw std::runtime_error("TEL SHM NOT OPEN. ABORT.");
    long off = rec(r).beg_off;
    if (off <= 0 || (long)m_bufsize < off + recsize())
      throw std::runtime_error("TEL RECORD OUTSIDE THE SHM. ABORT.");
    return {(int8_t*)m_bufptr + off, (size_t)recsize()};
  }

  View<int8_t> TELRing::view(int r, int beam) const {
    checkbeam(beam);
    View<int8_t> all = view(r);
    return {all.data + (long)beam * blksize(), (size_t)blksize()};
  }

  void TELRing::getrec(int r, int beam, int8_t* out) const {
    View<int8_t> v = view(r, beam);
    std::memcpy(out, v.data, v.size);
  }

  std::vector<int8_t> TELRing::getrec(int r, int beam) const {
    std::vector<int8_t> out(blksize());
    getrec(r, beam, out.data());
    return out;
  }

  void TELRing::putrec(int r, int beam, const int8_t* in) {
    if (m_mode != WRITE) throw std::runtime_error("TEL SHM NOT OPEN FOR WRITING. ABORT.");
    View<int8_t> v = view(r, beam);
    std::memcpy(v.data, in, v.size);
  }

  std::vector<int8_t> TELRing::getblk(int beam, unsigned seq) const {
    int r = findrec(seq);
    if (r < 0) throw std::runtime_error("BLOCK NOT IN THE TEL SHM. ABORT.");
    return getrec(r, beam);
  }

  std::vector<int8_t> TELRing::getblks(int beam, unsigned seq0, unsigned seqN) const {
    if (seqN < seq0) throw std::runtime_error("LAST BLOCK BEFORE FIRST BLOCK. ABORT.");
    std::vector<int8_t> out;
    out.reserve((size_t)(seqN - seq0 + 1) * blksize());
    for (unsigned seq = seq0; seq <= seqN; ++seq) {
      int r = findrec(seq);
      if (r < 0) throw std::runtime_error("BLOCK NOT IN THE TEL SHM. ABORT.");
      View<int8_t> v = view(r, beam);
      out.insert(out.end(), v.begin(), v.end());
    }
    return out;
  }

  std::vector<int8_t> TELRing::getslice(int beam, double tbeg, double tend) const {
    if (tend <= tbeg || tbeg < 0) throw std::runtime_error("INVALID TIME RANGE. ABORT.");
    long n0 = std::lround(tbeg / dt());
    long n1 = std::lround(tend / dt());
    if (n1 <= n0) throw std::runtime_error("TIME RANGE SHORTER THAN A SAMPLE. ABORT.");
    unsigned seq0 = (unsigned)(n0 / blksamps());
    unsigned seqN = (unsigned)((n1 - 1) / blksamps());
    std::vector<int8_t> all = getblks(beam, seq0, seqN);
    long skip = n0 - (long)seq0 * blksamps();
    return std::vector<int8_t>(all.begin() + skip * nf(), all.begin() + (skip + n1 - n0) * nf());
  }
}  // namespace shazam
