import WarningNotice from './WarningNotice.jsx';
import { useContext } from 'react';
import { createPortal } from 'react-dom';
import { InformationContext } from './informationContext.js';

export default function InfoNotice({ children, label = 'Additional information' }) {
  const scope = useContext(InformationContext);
  const notice = <WarningNotice tone="info" label={label}>{children}</WarningNotice>;
  return scope ? (scope.host ? createPortal(notice, scope.host) : null) : notice;
}
