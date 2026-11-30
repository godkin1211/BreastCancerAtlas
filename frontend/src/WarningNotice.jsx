import { useEffect, useId, useRef, useState } from 'react';
import './WarningNotice.css';

export default function WarningNotice({ children, label = 'Analysis warnings', tone = 'warning' }) {
  const [open, setOpen] = useState(false);
  const id = useId();
  const container = useRef(null);
  const trigger = useRef(null);

  useEffect(() => {
    if (!open) return;
    function dismissOutside(event) {
      if (!container.current?.contains(event.target)) setOpen(false);
    }
    function dismissEscape(event) {
      if (event.key !== 'Escape') return;
      event.stopPropagation();
      setOpen(false);
      trigger.current?.focus();
    }
    document.addEventListener('pointerdown', dismissOutside);
    document.addEventListener('keydown', dismissEscape, true);
    return () => {
      document.removeEventListener('pointerdown', dismissOutside);
      document.removeEventListener('keydown', dismissEscape, true);
    };
  }, [open]);

  return (
    <div className={`warning-notice${tone === 'info' ? ' warning-notice--info' : ''}`} ref={container}
      onClick={(event) => {
        if (tone !== 'info') return;
        event.stopPropagation();
        // Help inside a native summary must not toggle the analysis panel.
        // Preserve actual hyperlinks in the explanatory text.
        if (event.target.closest('summary') && !event.target.closest('a[href]')) event.preventDefault();
      }}>
      <button ref={trigger} type="button" className="warning-notice__trigger"
        aria-label={label} aria-expanded={open} aria-controls={id}
        title={label} onClick={() => setOpen((current) => !current)}>
        <svg width="22" height="22" viewBox="0 0 24 24" fill="none" aria-hidden="true">
          <circle cx="12" cy="12" r="9" stroke="currentColor" strokeWidth="1.8" />
          {tone === 'info' ? (
            <>
              <circle cx="12" cy="7" r="1.2" fill="currentColor" />
              <path d="M12 11v6" stroke="currentColor" strokeWidth="2" strokeLinecap="round" />
            </>
          ) : (
            <>
              <path d="M12 7v6" stroke="currentColor" strokeWidth="2" strokeLinecap="round" />
              <circle cx="12" cy="17" r="1.2" fill="currentColor" />
            </>
          )}
        </svg>
      </button>
      <div id={id} className="warning-notice__panel" role="region" aria-label={label} hidden={!open}>
        <div className="warning-notice__header">
          <strong>{label}</strong>
          <button type="button" className="warning-notice__close" aria-label={tone === 'info' ? 'Close information' : 'Close warnings'}
            onClick={() => { setOpen(false); trigger.current?.focus(); }}>×</button>
        </div>
        <div className="warning-notice__content">{children}</div>
      </div>
    </div>
  );
}
