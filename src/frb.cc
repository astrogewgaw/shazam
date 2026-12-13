#include "shazam/frb.h"

#include <sys/ipc.h>
#include <sys/shm.h>

#include <cmath>
#include <cstring>
#include <stdexcept>
#include <utility>

namespace shazam {
  constexpr double KDM = 1 / 2.41e-4;

  FRBRing::FRBRing(int hdrkey, int bufkey) : m_mode(READ), m_hdrkey(hdrkey), m_bufkey(bufkey) {
    m_hdrid = shmget(m_hdrkey, 0, 0);
    if (m_hdrid < 0) throw std::runtime_error("UNABLE TO GET FRB HDR SHM ID. ABORT.");
    m_hdrptr = (BeamHeaderType*)shmat(m_hdrid, nullptr, SHM_RDONLY);
    if ((void*)m_hdrptr == (void*)-1) {
      m_hdrptr = nullptr;
      throw std::runtime_error("FAILED TO ATTACH TO FRB HDR SHM. ABORT.");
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

  FRBRing::FRBRing(const BeamHeaderType& hdr, int hdrkey, int bufkey)
      : m_mode(WRITE), m_hdrkey(hdrkey), m_bufkey(bufkey) {
    m_hdrid = shmget(m_hdrkey, sizeof(BeamHeaderType), IPC_CREAT | 0666);
    if (m_hdrid < 0) throw std::runtime_error("UNABLE TO CREATE FRB HDR SHM. ABORT.");
    m_hdrptr = (BeamHeaderType*)shmat(m_hdrid, nullptr, 0);
    if ((void*)m_hdrptr == (void*)-1) {
      m_hdrptr = nullptr;
      throw std::runtime_error("FAILED TO ATTACH TO FRB HDR SHM. ABORT.");
    }
    try {
      std::memcpy(m_hdrptr, &hdr, sizeof(BeamHeaderType));
      m_info = parsehdr(m_hdrptr);
      attachbuf(0);
      std::memset(m_bufptr, 0, sizeof(BeamBufferType));
      m_bufptr->empty = 1;
      m_bufptr->nbeams = (unsigned)nbeams();
      m_bufptr->blksize = (unsigned)subsize();
    } catch (...) {
      detach();
      throw;
    }
    m_opened = true;
  }

  FRBRing::~FRBRing() { detach(); }

  FRBRing::FRBRing(FRBRing&& other) noexcept { *this = std::move(other); }

  FRBRing& FRBRing::operator=(FRBRing&& other) noexcept {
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
      m_dataptr = std::exchange(other.m_dataptr, nullptr);
      m_info = std::move(other.m_info);
    }
    return *this;
  }

  void FRBRing::destroy(int hdrkey, int bufkey) {
    for (int key : {hdrkey, bufkey}) {
      int id = shmget(key, 0, 0);
      if (id >= 0) shmctl(id, IPC_RMID, nullptr);
    }
  }

  void FRBRing::attachbuf(int flags) {
    if (nf() <= 0) throw std::runtime_error("FRB HEADER HAS NO CHANNELS. ABORT.");
    if (nbeams() <= 0) throw std::runtime_error("FRB HEADER HAS NO BEAMS. ABORT.");
    if (flags & SHM_RDONLY) {
      m_bufid = shmget(m_bufkey, 0, 0);
      if (m_bufid < 0) throw std::runtime_error("UNABLE TO GET FRB BUF SHM ID. ABORT.");
      struct shmid_ds ds;
      if (shmctl(m_bufid, IPC_STAT, &ds) < 0)
        throw std::runtime_error("UNABLE TO STAT FRB BUF SHM. ABORT.");
      if ((long)ds.shm_segsz < shmsize())
        throw std::runtime_error("FRB BUF SHM SMALLER THAN THE HEADER SAYS. ABORT.");
    } else {
      m_bufid = shmget(m_bufkey, shmsize(), IPC_CREAT | 0666);
      if (m_bufid < 0) throw std::runtime_error("UNABLE TO CREATE FRB BUF SHM. ABORT.");
    }
    m_bufptr = (BeamBufferType*)shmat(m_bufid, nullptr, flags & SHM_RDONLY);
    if ((void*)m_bufptr == (void*)-1) {
      m_bufptr = nullptr;
      throw std::runtime_error("FAILED TO ATTACH TO FRB BUF SHM. ABORT.");
    }
    m_dataptr = (uint8_t*)m_bufptr + sizeof(BeamBufferType);
  }

  void FRBRing::detach() noexcept {
    if (m_bufptr != nullptr) shmdt(m_bufptr);
    if (m_hdrptr != nullptr) shmdt(m_hdrptr);
    m_bufptr = nullptr;
    m_hdrptr = nullptr;
    m_dataptr = nullptr;
    m_opened = false;
  }

  void FRBRing::update() {
    if (!m_opened) throw std::runtime_error("FRB SHM NOT OPEN. ABORT.");
    HeaderInfo info = parsehdr(m_hdrptr);
    if (info.nf != m_info.nf || info.nbeamspernode != m_info.nbeamspernode)
      throw std::runtime_error("FRB HEADER CHANGED THE BUFFER LAYOUT. REOPEN. ABORT.");
    m_info = std::move(info);
  }

  bool FRBRing::available(unsigned seq) const {
    if (!m_opened || empty()) return false;
    return (seq < curblk()) && (seq + maxblks() > curblk());
  }

  double FRBRing::unixtime(int slot) const {
    int s = wrap(slot);
    return shazam::unixtime(m_bufptr->timestamps[s], m_bufptr->nanoseconds[s]);
  }

  std::vector<std::chrono::system_clock::time_point> FRBRing::timestamps() const {
    std::vector<std::chrono::system_clock::time_point> stamps;
    for (int s = 0; s < maxblks(); ++s) {
      stamps.push_back(std::chrono::system_clock::time_point{
          std::chrono::duration_cast<std::chrono::system_clock::duration>(
              std::chrono::seconds{m_bufptr->timestamps[s].tv_sec}
              + std::chrono::microseconds{m_bufptr->timestamps[s].tv_usec}
              + std::chrono::nanoseconds{(long)m_bufptr->nanoseconds[s]})});
    }
    return stamps;
  }

  void FRBRing::checkbeam(int beam) const {
    if (!m_opened) throw std::runtime_error("FRB SHM NOT OPEN. ABORT.");
    if (beam < 0 || beam >= nbeams()) throw std::runtime_error("BEAM OUT OF RANGE. ABORT.");
  }

  View<uint8_t> FRBRing::view(int slot, int beam) const {
    checkbeam(beam);
    long off = ((long)wrap(slot) * nbeams() + beam) * blksize();
    return {m_dataptr + off, (size_t)blksize()};
  }

  View<uint8_t> FRBRing::view(int slot, int beam, int sub) const {
    if (sub < 0 || sub >= subblks()) throw std::runtime_error("SUB-BLOCK OUT OF RANGE. ABORT.");
    View<uint8_t> blk = view(slot, beam);
    return {blk.data + (long)sub * subsize(), (size_t)subsize()};
  }

  void FRBRing::putblk(int slot, int beam, const uint8_t* in) {
    if (m_mode != WRITE) throw std::runtime_error("FRB SHM NOT OPEN FOR WRITING. ABORT.");
    View<uint8_t> v = view(slot, beam);
    std::memcpy(v.data, in, v.size);
  }

  void FRBRing::putsub(int slot, int beam, int sub, const uint8_t* in) {
    if (m_mode != WRITE) throw std::runtime_error("FRB SHM NOT OPEN FOR WRITING. ABORT.");
    View<uint8_t> v = view(slot, beam, sub);
    std::memcpy(v.data, in, v.size);
  }

  std::vector<uint8_t> FRBRing::getblk(int beam, unsigned seq) const {
    if (!available(seq)) throw std::runtime_error("BLOCK NOT AVAILABLE IN THE FRB SHM. ABORT.");
    View<uint8_t> v = view((int)(seq % maxblks()), beam);
    return std::vector<uint8_t>(v.begin(), v.end());
  }

  std::vector<uint8_t> FRBRing::getblks(int beam, unsigned seq0, unsigned seqN) const {
    if (seqN < seq0) throw std::runtime_error("LAST BLOCK BEFORE FIRST BLOCK. ABORT.");
    std::vector<uint8_t> out;
    out.reserve((size_t)(seqN - seq0 + 1) * blksize());
    for (unsigned seq = seq0; seq <= seqN; ++seq) {
      if (!available(seq)) throw std::runtime_error("BLOCK NOT AVAILABLE IN THE FRB SHM. ABORT.");
      View<uint8_t> v = view((int)(seq % maxblks()), beam);
      out.insert(out.end(), v.begin(), v.end());
    }
    return out;
  }

  std::vector<uint8_t> FRBRing::getslice(int beam, double tbeg, double tend) const {
    if (tend <= tbeg || tbeg < 0) throw std::runtime_error("INVALID TIME RANGE. ABORT.");
    long n0 = std::lround(tbeg / dt());
    long n1 = std::lround(tend / dt());
    if (n1 <= n0) throw std::runtime_error("TIME RANGE SHORTER THAN A SAMPLE. ABORT.");
    unsigned seq0 = (unsigned)(n0 / blksamps());
    unsigned seqN = (unsigned)((n1 - 1) / blksamps());
    std::vector<uint8_t> all = getblks(beam, seq0, seqN);
    long skip = n0 - (long)seq0 * blksamps();
    return std::vector<uint8_t>(all.begin() + skip * nf(), all.begin() + (skip + n1 - n0) * nf());
  }

  std::vector<uint8_t> FRBRing::getburst(int beam, double t0, double dm, double width) const {
    double delay = KDM * dm * (std::pow(m_info.fl, -2) - std::pow(m_info.fh, -2));
    return getslice(beam, std::max(0.0, t0 - width), t0 + width + delay);
  }
}  // namespace shazam
