if ('IntersectionObserver' in window && !matchMedia('(prefers-reduced-motion: reduce)').matches) {
  const observer = new IntersectionObserver(entries => {
    for (const entry of entries) {
      const video = entry.target;
      if (entry.isIntersecting && entry.intersectionRatio >= 0.4) {
        observer.unobserve(video);
        video.play().catch(() => {});
      }
    }
  }, {threshold: [0.4]});
  for (const video of document.querySelectorAll('video')) observer.observe(video);
}
